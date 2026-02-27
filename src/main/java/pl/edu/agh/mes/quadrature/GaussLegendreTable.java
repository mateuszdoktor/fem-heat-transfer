package pl.edu.agh.mes.quadrature;

import java.util.Map;

/**
 * Lookup table for Gauss-Legendre quadrature points and weights on the interval [-1, 1].
 * Supports 1 to 4 integration points.
 */
public class GaussLegendreTable {

    private static final Map<Integer, double[]> POINTS = Map.of(
            1, new double[]{0.0},
            2, new double[]{-1.0 / Math.sqrt(3.0), 1.0 / Math.sqrt(3.0)},
            3, new double[]{-Math.sqrt(3.0 / 5.0), 0.0, Math.sqrt(3.0 / 5.0)},
            4, new double[]{-0.861136311594053, -0.339981043584856, 0.339981043584856, 0.861136311594053}
    );

    private static final Map<Integer, double[]> WEIGHTS = Map.of(
            1, new double[]{2.0},
            2, new double[]{1.0, 1.0},
            3, new double[]{5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0},
            4, new double[]{0.347854845137454, 0.652145154862546, 0.652145154862546, 0.347854845137454}
    );

    private final double[] points;
    private final double[] weights;

    public GaussLegendreTable(int n) {
        if (!POINTS.containsKey(n) || !WEIGHTS.containsKey(n))
            throw new IllegalArgumentException("Gauss quadrature not supported for n=" + n + " (supported: 1-4)");
        points = POINTS.get(n);
        weights = WEIGHTS.get(n);
    }

    public double[] getPoints()     { return points; }
    public double[] getWeights()    { return weights; }
    public double getPoint(int n)   { return points[n]; }
    public double getWeight(int n)  { return weights[n]; }
}
