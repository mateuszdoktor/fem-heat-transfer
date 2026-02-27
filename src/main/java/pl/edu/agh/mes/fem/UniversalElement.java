package pl.edu.agh.mes.fem;

import pl.edu.agh.mes.quadrature.GaussLegendreTable;

/**
 * Precomputed reference (universal) element for 4-node bilinear quadrilateral (Q4).
 * Stores shape function derivatives dN/dξ and dN/dη, coordinates of Gauss integration
 * points, and their combined weights for 2D numerical integration.
 */
public class UniversalElement {
    public final double[][] dN_dKSI;
    public final double[][] dN_dETA;
    public final double[] ksiPC;
    public final double[] etaPC;
    public final double[] weights;
    public final int nPC;

    public UniversalElement(int n) {
        GaussLegendreTable gauss = new GaussLegendreTable(n);
        double[] points = gauss.getPoints();
        double[] w = gauss.getWeights();

        this.nPC = n * n;
        dN_dKSI = new double[nPC][4];
        dN_dETA = new double[nPC][4];
        ksiPC = new double[nPC];
        etaPC = new double[nPC];
        weights = new double[nPC];

        int pc = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double ksi = points[j];
                double eta = points[i];
                ksiPC[pc] = ksi;
                etaPC[pc] = eta;
                weights[pc] = w[i] * w[j];

                dN_dKSI[pc][0] = -0.25 * (1 - eta);
                dN_dKSI[pc][1] =  0.25 * (1 - eta);
                dN_dKSI[pc][2] =  0.25 * (1 + eta);
                dN_dKSI[pc][3] = -0.25 * (1 + eta);

                dN_dETA[pc][0] = -0.25 * (1 - ksi);
                dN_dETA[pc][1] = -0.25 * (1 + ksi);
                dN_dETA[pc][2] =  0.25 * (1 + ksi);
                dN_dETA[pc][3] =  0.25 * (1 - ksi);

                pc++;
            }
        }
    }

    public static double[] shapeFunctions(double ksi, double eta) {
        return new double[]{
            0.25 * (1 - ksi) * (1 - eta),
            0.25 * (1 + ksi) * (1 - eta),
            0.25 * (1 + ksi) * (1 + eta),
            0.25 * (1 - ksi) * (1 + eta)
        };
    }
}
