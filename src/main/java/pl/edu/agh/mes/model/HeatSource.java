package pl.edu.agh.mes.model;

/**
 * Functional interface for a spatially-varying volumetric heat source Q(x, y).
 * Implementations return the heat generation rate [W/m³] at a given physical point.
 */
@FunctionalInterface
public interface HeatSource {
    double evaluate(double x, double y);
}
