package pl.edu.agh.mes.solver;

/**
 * Container for the assembled global FEM system: stiffness matrix H (including
 * convection contributions), capacitance matrix C, load vector P, and the
 * solution temperature vector.
 */
public class SystemOfEquation {
    public double[][] hGlobal;
    public double[][] cGlobal;
    public double[] pGlobal;
    public double[] temperatures;

    public SystemOfEquation(double[][] hGlobal, double[][] cGlobal, double[] pGlobal) {
        this.hGlobal = hGlobal;
        this.cGlobal = cGlobal;
        this.pGlobal = pGlobal;
        this.temperatures = new double[pGlobal.length];
    }

    public void printResults() {
        System.out.println("\n===========================================");
        System.out.println("SOLUTION - NODE TEMPERATURES");
        System.out.println("===========================================");

        for (int i = 0; i < temperatures.length; i++) {
            System.out.printf("Node %d: T = %.6f°C%n", i + 1, temperatures[i]);
        }

        System.out.println("===========================================\n");
    }
}
