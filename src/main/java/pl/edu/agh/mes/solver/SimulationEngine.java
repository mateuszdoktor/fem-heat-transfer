package pl.edu.agh.mes.solver;

import java.text.DecimalFormat;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;

import pl.edu.agh.mes.fem.LocalMatrixCalculator;
import pl.edu.agh.mes.fem.UniversalElement;
import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.GlobalData;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.HeatSource;
import pl.edu.agh.mes.model.Node;

/**
 * Orchestrates the full FEM simulation: computes local element matrices (in parallel
 * for large meshes), assembles the global system, and performs time integration using
 * the θ-scheme (Explicit Euler / Crank-Nicolson / Implicit Euler).
 */
public class SimulationEngine {

    private static final DecimalFormat DF6 = new DecimalFormat("#.######");

    /** Minimum number of elements/DOFs to justify parallel overhead */
    private static final int PARALLEL_THRESHOLD = 64;

    public static SimulationResult runFullSimulation(Grid grid, GlobalData gd,
                                                     int integrationPoints,
                                                     HeatSource heatSource) {
        var elemUniv = new UniversalElement(integrationPoints);

        int nThreads = Runtime.getRuntime().availableProcessors();
        boolean useParallel = grid.elements.size() >= PARALLEL_THRESHOLD;
        System.out.printf("Computing local matrices... (%d elements, %d threads, parallel=%s)%n",
                grid.elements.size(), nThreads, useParallel);

        long t0 = System.nanoTime();
        if (useParallel) {
            grid.elements.parallelStream().forEach(elem ->
                    LocalMatrixCalculator.calculateAllLocalMatrices(elem, grid.nodes, elemUniv,
                            gd.getConductivity(), gd.getAlpha(), gd.getAmbientTemp(),
                            gd.getDensity(), gd.getSpecificHeat(), heatSource));
        } else {
            for (Element elem : grid.elements) {
                LocalMatrixCalculator.calculateAllLocalMatrices(elem, grid.nodes, elemUniv,
                        gd.getConductivity(), gd.getAlpha(), gd.getAmbientTemp(),
                        gd.getDensity(), gd.getSpecificHeat(), heatSource);
            }
        }
        long t1 = System.nanoTime();
        System.out.printf("Local matrices computed in %.3f ms%n", (t1 - t0) / 1e6);

        long t2 = System.nanoTime();
        var system = GlobalMatrixAssembler.assembleGlobalSystem(grid);
        System.out.printf("Global assembly completed in %.3f ms%n", (System.nanoTime() - t2) / 1e6);

        if (grid.nN <= 30) {
            printGlobal(system);
        }

        String schemeName = switch ((int) (gd.getTheta() * 10)) {
            case 0  -> "Explicit Euler";
            case 5  -> "Crank-Nicolson";
            case 10 -> "Implicit Euler";
            default -> String.format("theta=%.2f", gd.getTheta());
        };
        System.out.println("Time scheme: " + schemeName);

        return runSim(system, grid.nodes, gd);
    }

    // [C/dt + theta*H] * T^(n+1) = [C/dt - (1-theta)*H] * T^n + P
    private static SimulationResult runSim(SystemOfEquation sys, List<Node> nodes, GlobalData gd) {
        int n = nodes.size();
        double dt = gd.getSimulationStepTime();
        double total = gd.getSimulationTime();
        double theta = gd.getTheta();
        boolean parallelSolve = n >= PARALLEL_THRESHOLD;

        SimulationResult simResult = new SimulationResult();

        double[] T = new double[n];
        Arrays.fill(T, gd.getInitialTemp());

        for (int i = 0; i < n; i++) {
            if (nodes.get(i).dirichletBC) {
                T[i] = nodes.get(i).dirichletTemp;
            }
        }
        simResult.addSnapshot(0.0, T);

        long simStart = System.nanoTime();
        int totalSteps = (int) Math.ceil(total / dt);

        for (int step = 1; step <= totalSteps; step++) {
            double[][] A = new double[n][n];
            double[] b = new double[n];

            if (parallelSolve) {
                // Parallel row-wise construction of system matrix A and RHS vector b
                final double[] Tcurr = T;
                IntStream.range(0, n).parallel().forEach(i -> {
                    b[i] = sys.pGlobal[i];
                    for (int j = 0; j < n; j++) {
                        A[i][j] = sys.cGlobal[i][j] / dt + theta * sys.hGlobal[i][j];
                        b[i] += (sys.cGlobal[i][j] / dt - (1.0 - theta) * sys.hGlobal[i][j]) * Tcurr[j];
                    }
                });
            } else {
                for (int i = 0; i < n; i++) {
                    b[i] = sys.pGlobal[i];
                    for (int j = 0; j < n; j++) {
                        A[i][j] = sys.cGlobal[i][j] / dt + theta * sys.hGlobal[i][j];
                        b[i] += (sys.cGlobal[i][j] / dt - (1.0 - theta) * sys.hGlobal[i][j]) * T[j];
                    }
                }
            }

            GlobalMatrixAssembler.applyDirichletBC(A, b, nodes);
            T = LinearSolver.solve(A, b);

            double min = Arrays.stream(T).min().orElse(0);
            double max = Arrays.stream(T).max().orElse(0);
            double time = Math.min(step * dt, total);
            System.out.printf("Step %d, Time = %.2f s -> Tmin = %.4f, Tmax = %.4f%n",
                    step, time, min, max);
            simResult.addSnapshot(time, T);
        }

        double simMs = (System.nanoTime() - simStart) / 1e6;
        System.out.printf("Time integration completed in %.1f ms (%d steps, parallel=%s)%n",
                simMs, totalSteps, parallelSolve);

        sys.temperatures = T;
        sys.printResults();
        return simResult;
    }

    public static void printGlobal(SystemOfEquation sys) {
        System.out.println("Matrix H+Hbc");
        printMatrix(sys.hGlobal);
        System.out.println("Matrix C");
        printMatrix(sys.cGlobal);
        System.out.println("Vector P");
        var sb = new StringBuilder();
        for (int i = 0; i < sys.pGlobal.length; i++) {
            if (i > 0) sb.append(' ');
            long r = Math.round(sys.pGlobal[i]);
            sb.append(Math.abs(sys.pGlobal[i] - r) < 0.001 ? r : DF6.format(sys.pGlobal[i]));
        }
        System.out.println(sb);
    }

    private static void printMatrix(double[][] m) {
        for (double[] row : m) {
            var sb = new StringBuilder();
            for (int j = 0; j < row.length; j++) {
                if (j > 0) sb.append(' ');
                sb.append(DF6.format(row[j]));
            }
            System.out.println(sb);
        }
    }
}
