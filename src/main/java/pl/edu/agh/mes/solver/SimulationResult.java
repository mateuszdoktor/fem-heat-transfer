package pl.edu.agh.mes.solver;

import java.util.ArrayList;
import java.util.List;

/**
 * Stores temperature field snapshots at each time step of the simulation.
 * Provides access to per-step temperature arrays and global min/max across all steps.
 */
public class SimulationResult {
    private final List<double[]> temperatureSnapshots = new ArrayList<>();
    private final List<Double> times = new ArrayList<>();

    public void addSnapshot(double time, double[] temperatures) {
        times.add(time);
        temperatureSnapshots.add(temperatures.clone());
    }

    public List<double[]> getSnapshots() { return temperatureSnapshots; }
    public List<Double> getTimes()       { return times; }
    public int getStepCount()            { return temperatureSnapshots.size(); }

    public double getGlobalMin() {
        double min = Double.MAX_VALUE;
        for (double[] snap : temperatureSnapshots)
            for (double t : snap)
                if (t < min) min = t;
        return min;
    }

    public double getGlobalMax() {
        double max = -Double.MAX_VALUE;
        for (double[] snap : temperatureSnapshots)
            for (double t : snap)
                if (t > max) max = t;
        return max;
    }
}
