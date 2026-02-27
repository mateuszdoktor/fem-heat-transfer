package pl.edu.agh.mes.fem;

import java.util.List;

import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.Node;

/**
 * Represents the 2×2 Jacobian matrix of the isoparametric mapping from the reference
 * element (ξ, η) to physical coordinates (x, y), together with its inverse and determinant.
 * Used to transform shape function derivatives from reference to physical space.
 */
public class Jacobian {
    /** Jacobian matrix J = [dx/dξ dy/dξ ; dx/dη dy/dη] */
    public double[][] J = new double[2][2];
    /** Inverse Jacobian matrix J⁻¹ */
    public double[][] J1 = new double[2][2];
    /** Determinant of the Jacobian det(J) */
    public double detJ;

    public static Jacobian calculate(Element element, List<Node> nodes,
                                     double[] dN_dKsi, double[] dN_dEta) {
        double dx_dKsi = 0, dx_dEta = 0, dy_dKsi = 0, dy_dEta = 0;

        for (int i = 0; i < 4; i++) {
            Node n = nodes.get(element.nodeIds[i] - 1);
            dx_dKsi += dN_dKsi[i] * n.x;
            dx_dEta += dN_dEta[i] * n.x;
            dy_dKsi += dN_dKsi[i] * n.y;
            dy_dEta += dN_dEta[i] * n.y;
        }

        Jacobian jac = new Jacobian();
        jac.J[0][0] = dx_dKsi;
        jac.J[0][1] = dy_dKsi;
        jac.J[1][0] = dx_dEta;
        jac.J[1][1] = dy_dEta;

        jac.detJ = jac.J[0][0] * jac.J[1][1] - jac.J[0][1] * jac.J[1][0];

        double invDet = 1.0 / jac.detJ;
        jac.J1[0][0] =  jac.J[1][1] * invDet;
        jac.J1[0][1] = -jac.J[0][1] * invDet;
        jac.J1[1][0] = -jac.J[1][0] * invDet;
        jac.J1[1][1] =  jac.J[0][0] * invDet;

        return jac;
    }
}
