package pl.edu.agh.mes.quadrature;

import java.util.function.BiFunction;
import java.util.function.Function;

/**
 * Generic numerical integration utility using Gauss-Legendre quadrature.
 * Provides methods for 1D and 2D integration of arbitrary functions on [-1, 1].
 */
public class GaussianQuadrature {

    public double integrate1D(Function<Double, Double> f, int n) {
        GaussLegendreTable gauss = new GaussLegendreTable(n);
        double result = 0.0;
        for (int i = 0; i < n; i++) {
            result += gauss.getWeight(i) * f.apply(gauss.getPoint(i));
        }
        return result;
    }

    public double integrate2D(BiFunction<Double, Double, Double> f, int n) {
        GaussLegendreTable gauss = new GaussLegendreTable(n);
        double result = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                result += gauss.getWeight(i) * gauss.getWeight(j)
                        * f.apply(gauss.getPoint(i), gauss.getPoint(j));
            }
        }
        return result;
    }
}
