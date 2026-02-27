package pl.edu.agh.mes;

import pl.edu.agh.mes.mesh.FileParser;
import pl.edu.agh.mes.mesh.MeshGenerator;
import pl.edu.agh.mes.model.GlobalData;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.HeatSource;
import pl.edu.agh.mes.solver.SimulationEngine;
import pl.edu.agh.mes.solver.SimulationResult;
import pl.edu.agh.mes.visualization.HeatMapVisualizer;

import java.io.IOException;

public class Main {

    public static void main(String[] args) {
        //demoHeatSource();
        demoMixedBC();
    }

    public static void demoHeatSource() {
        double W = 0.1, H = 0.1;
        int nX = 20, nY = 20;

        Grid grid = MeshGenerator.generate(W, H, nX, nY);

        GlobalData gd = new GlobalData();
        gd.setSimulationTime(200);
        gd.setSimulationStepTime(10);
        gd.setConductivity(25);
        gd.setAlpha(300);
        gd.setAmbientTemp(1200);
        gd.setInitialTemp(100);
        gd.setDensity(7800);
        gd.setSpecificHeat(700);
        gd.setTheta(0.5);

        double cx = W / 2, cy = H / 2;
        double sigma2 = 0.0003;
        HeatSource source = (x, y) ->
                5e7 * Math.exp(-((x - cx) * (x - cx) + (y - cy) * (y - cy)) / sigma2);

        SimulationResult result = SimulationEngine.runFullSimulation(grid, gd, 3, source);
        HeatMapVisualizer.show(grid, result);
    }


    public static void demoMixedBC() {
        double W = 0.1, H = 0.1;
        int nX = 15, nY = 15;

        Grid grid = MeshGenerator.generate(W, H, nX, nY);

        MeshGenerator.setDirichletBC(grid, W, H, MeshGenerator.Edge.LEFT, 300.0);
        MeshGenerator.clearRobinBC(grid, W, H, MeshGenerator.Edge.RIGHT);

        GlobalData gd = new GlobalData();
        gd.setSimulationTime(200);
        gd.setSimulationStepTime(10);
        gd.setConductivity(25);
        gd.setAlpha(300);
        gd.setAmbientTemp(1200);
        gd.setInitialTemp(100);
        gd.setDensity(7800);
        gd.setSpecificHeat(700);
        gd.setTheta(0.5);

        SimulationResult result = SimulationEngine.runFullSimulation(grid, gd, 3, null);
        HeatMapVisualizer.show(grid, result);
    }


    public static void full(String filename, int integrationPoints) {
        full(filename, integrationPoints, false);
    }

    public static void full(String filename, int integrationPoints, boolean visualize) {
        try {
            var result = FileParser.parseFile(filename);
            SimulationResult simResult = SimulationEngine.runFullSimulation(
                    result.grid, result.globalData, integrationPoints, null);
            if (visualize) {
                HeatMapVisualizer.show(result.grid, simResult);
            }
        } catch (IOException e) {
            System.err.println("File read error: " + e.getMessage());
        }
    }
}
