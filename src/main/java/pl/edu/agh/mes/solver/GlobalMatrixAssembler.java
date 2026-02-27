package pl.edu.agh.mes.solver;

import java.util.List;

import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.Node;

/**
 * Assembles element-level matrices into the global system of equations by scattering
 * local contributions according to element connectivity. Also applies Dirichlet
 * boundary conditions via row/column elimination.
 */
public class GlobalMatrixAssembler {

    public static SystemOfEquation assembleGlobalSystem(Grid grid) {
        int N = grid.nodes.size();
        double[][] hGlobal = new double[N][N];
        double[][] cGlobal = new double[N][N];
        double[] pGlobal = new double[N];

        for (Element e : grid.elements) {
            for (int i = 0; i < 4; i++) {
                int glob_i = e.nodeIds[i] - 1;
                pGlobal[glob_i] += e.localP[i];

                if (e.localQ != null) {
                    pGlobal[glob_i] += e.localQ[i];
                }

                for (int j = 0; j < 4; j++) {
                    int glob_j = e.nodeIds[j] - 1;
                    hGlobal[glob_i][glob_j] += e.localH[i][j];
                    cGlobal[glob_i][glob_j] += e.localC[i][j];
                }
            }
        }

        return new SystemOfEquation(hGlobal, cGlobal, pGlobal);
    }

    public static void applyDirichletBC(double[][] A, double[] b, List<Node> nodes) {
        int n = nodes.size();
        for (int i = 0; i < n; i++) {
            Node node = nodes.get(i);
            if (!node.dirichletBC) continue;

            double T_D = node.dirichletTemp;

            for (int j = 0; j < n; j++) {
                if (j != i) {
                    b[j] -= A[j][i] * T_D;
                    A[j][i] = 0;
                    A[i][j] = 0;
                }
            }

            A[i][i] = 1.0;
            b[i] = T_D;
        }
    }
}
