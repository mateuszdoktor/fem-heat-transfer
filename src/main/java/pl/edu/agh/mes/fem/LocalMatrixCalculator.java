package pl.edu.agh.mes.fem;

import java.util.List;

import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.HeatSource;
import pl.edu.agh.mes.model.Node;
import pl.edu.agh.mes.quadrature.GaussLegendreTable;

/**
 * Computes element-level (local) FEM matrices and vectors for 4-node quad elements:
 * <ul>
 *   <li><b>H</b> – stiffness matrix (conductivity)</li>
 *   <li><b>C</b> – capacitance matrix (thermal inertia)</li>
 *   <li><b>Hbc</b> – boundary convection matrix (Robin BC)</li>
 *   <li><b>P</b> – load vector (convection + Neumann flux)</li>
 *   <li><b>Q</b> – volumetric heat source vector</li>
 * </ul>
 * All integrals are evaluated via Gauss-Legendre quadrature.
 */
public class LocalMatrixCalculator {

    public static void calculateAllLocalMatrices(Element element, List<Node> nodes,
                                                 UniversalElement elemUniv,
                                                 double k, double alpha, double tempAmb,
                                                 double rho, double c) {
        calculateAllLocalMatrices(element, nodes, elemUniv, k, alpha, tempAmb, rho, c, null);
    }

    public static void calculateAllLocalMatrices(Element element, List<Node> nodes,
                                                 UniversalElement elemUniv,
                                                 double k, double alpha, double tempAmb,
                                                 double rho, double c, HeatSource heatSource) {
        int nPC = elemUniv.nPC;

        element.dNdx = new double[nPC][4];
        element.dNdy = new double[nPC][4];
        element.localH = new double[4][4];
        element.localC = new double[4][4];

        for (int pc = 0; pc < nPC; pc++) {
            Jacobian J = Jacobian.calculate(element, nodes,
                    elemUniv.dN_dKSI[pc], elemUniv.dN_dETA[pc]);

            for (int i = 0; i < 4; i++) {
                element.dNdx[pc][i] = J.J1[0][0] * elemUniv.dN_dKSI[pc][i]
                                    + J.J1[0][1] * elemUniv.dN_dETA[pc][i];
                element.dNdy[pc][i] = J.J1[1][0] * elemUniv.dN_dKSI[pc][i]
                                    + J.J1[1][1] * elemUniv.dN_dETA[pc][i];
            }

            double[] N = UniversalElement.shapeFunctions(elemUniv.ksiPC[pc], elemUniv.etaPC[pc]);
            double detJ = J.detJ;
            double w = elemUniv.weights[pc];

            for (int i = 0; i < 4; i++) {
                for (int j = 0; j < 4; j++) {
                    element.localH[i][j] += k * (element.dNdx[pc][i] * element.dNdx[pc][j]
                            + element.dNdy[pc][i] * element.dNdy[pc][j]) * detJ * w;
                    element.localC[i][j] += rho * c * N[i] * N[j] * detJ * w;
                }
            }
        }

        int gaussPoints1D = (int) Math.round(Math.sqrt(elemUniv.nPC));
        calculateBoundaryConditions(element, nodes, alpha, tempAmb, gaussPoints1D);

        if (heatSource != null) {
            calculateHeatSourceVector(element, nodes, elemUniv, heatSource);
        }

        addMatrix(element.localH, element.localHbc);
    }

    private static void calculateBoundaryConditions(Element element, List<Node> nodes,
                                                    double alpha, double tempAmb, int gaussPoints) {
        element.localHbc = new double[4][4];
        element.localP = new double[4];

        GaussLegendreTable gauss = new GaussLegendreTable(gaussPoints);
        double[] gp = gauss.getPoints();
        double[] gw = gauss.getWeights();

        for (int edge = 0; edge < 4; edge++) {
            int[] nodeIdx = Surface.getEdgeNodes(edge);
            Node n1 = nodes.get(element.nodeIds[nodeIdx[0]] - 1);
            Node n2 = nodes.get(element.nodeIds[nodeIdx[1]] - 1);

            boolean isRobin = n1.BC && n2.BC;
            boolean isNeumann = !isRobin
                    && (n1.neumannFlux != 0 || n2.neumannFlux != 0)
                    && (n1.neumannFlux != 0 && n2.neumannFlux != 0
                        || n1.hasAnyBC() && n2.hasAnyBC());

            if (!isRobin && !isNeumann) continue;

            double jacEdge = calculateEdgeJacobian(element, nodes, edge);

            if (isRobin) {
                for (int g = 0; g < gp.length; g++) {
                    double[] N = Surface.N_on_edge(edge, gp[g]);
                    double factor = alpha * jacEdge * gw[g];
                    for (int i = 0; i < 4; i++) {
                        element.localP[i] += factor * tempAmb * N[i];
                        for (int j = 0; j < 4; j++) {
                            element.localHbc[i][j] += factor * N[i] * N[j];
                        }
                    }
                }
            } else {
                double q1 = n1.neumannFlux;
                double q2 = n2.neumannFlux;
                for (int g = 0; g < gp.length; g++) {
                    double[] N = Surface.N_on_edge(edge, gp[g]);
                    double n1Shape = 0.5 * (1.0 - gp[g]);
                    double n2Shape = 0.5 * (1.0 + gp[g]);
                    double qg = n1Shape * q1 + n2Shape * q2;
                    double factor = jacEdge * gw[g];
                    for (int i = 0; i < 4; i++) {
                        element.localP[i] += factor * qg * N[i];
                    }
                }
            }
        }
    }

    private static void calculateHeatSourceVector(Element element, List<Node> nodes,
                                                  UniversalElement elemUniv, HeatSource heatSource) {
        element.localQ = new double[4];
        int nPC = elemUniv.nPC;

        for (int pc = 0; pc < nPC; pc++) {
            double[] N = UniversalElement.shapeFunctions(elemUniv.ksiPC[pc], elemUniv.etaPC[pc]);
            Jacobian J = Jacobian.calculate(element, nodes,
                    elemUniv.dN_dKSI[pc], elemUniv.dN_dETA[pc]);

            double xPhys = 0, yPhys = 0;
            for (int i = 0; i < 4; i++) {
                Node n = nodes.get(element.nodeIds[i] - 1);
                xPhys += N[i] * n.x;
                yPhys += N[i] * n.y;
            }

            double Q = heatSource.evaluate(xPhys, yPhys);
            double detJ = J.detJ;
            double w = elemUniv.weights[pc];

            for (int i = 0; i < 4; i++) {
                element.localQ[i] += N[i] * Q * detJ * w;
            }
        }
    }

    private static double calculateEdgeJacobian(Element element, List<Node> nodes, int edge) {
        int[] nodeIdx = Surface.getEdgeNodes(edge);
        Node n1 = nodes.get(element.nodeIds[nodeIdx[0]] - 1);
        Node n2 = nodes.get(element.nodeIds[nodeIdx[1]] - 1);
        double dx = n2.x - n1.x;
        double dy = n2.y - n1.y;
        return 0.5 * Math.sqrt(dx * dx + dy * dy);
    }

    private static void addMatrix(double[][] target, double[][] source) {
        for (int i = 0; i < target.length; i++) {
            for (int j = 0; j < target[i].length; j++) {
                target[i][j] += source[i][j];
            }
        }
    }
}
