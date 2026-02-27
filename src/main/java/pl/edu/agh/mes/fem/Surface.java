package pl.edu.agh.mes.fem;

/**
 * Provides shape function evaluation on element edges (surfaces in 2D) for computing
 * boundary integrals (Robin convection and Neumann flux). Maps a 1D Gauss point on
 * an edge to the four Q4 shape function values.
 */
public class Surface {

    private static final int[][] EDGE_NODES = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};

    public static double[] N_on_edge(int edge, double a) {
        double[] N = new double[4];
        double n1 = 0.5 * (1.0 - a);
        double n2 = 0.5 * (1.0 + a);
        N[EDGE_NODES[edge][0]] = n1;
        N[EDGE_NODES[edge][1]] = n2;
        return N;
    }

    public static int[] getEdgeNodes(int edge) {
        return EDGE_NODES[edge];
    }
}
