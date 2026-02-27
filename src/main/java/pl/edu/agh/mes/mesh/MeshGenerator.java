package pl.edu.agh.mes.mesh;

import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.Node;

/**
 * Generates structured rectangular meshes of 4-node quadrilateral elements.
 * Provides methods to set Dirichlet, Neumann, and Robin boundary conditions
 * on specified edges (BOTTOM, RIGHT, TOP, LEFT).
 */
public class MeshGenerator {

    public static Grid generate(double width, double height, int nX, int nY) {
        Grid grid = new Grid();
        int nodesX = nX + 1;
        int nodesY = nY + 1;
        double dx = width / nX;
        double dy = height / nY;

        for (int j = 0; j < nodesY; j++) {
            for (int i = 0; i < nodesX; i++) {
                Node node = new Node(i * dx, j * dy);
                if (i == 0 || i == nX || j == 0 || j == nY) {
                    node.BC = true;
                }
                grid.nodes.add(node);
            }
        }

        for (int j = 0; j < nY; j++) {
            for (int i = 0; i < nX; i++) {
                Element elem = new Element();
                int bl = j * nodesX + i + 1;
                int br = bl + 1;
                int tl = bl + nodesX;
                int tr = tl + 1;
                elem.nodeIds[0] = bl;
                elem.nodeIds[1] = br;
                elem.nodeIds[2] = tr;
                elem.nodeIds[3] = tl;
                grid.elements.add(elem);
            }
        }

        grid.nN = grid.nodes.size();
        grid.nE = grid.elements.size();
        return grid;
    }

    public static void setDirichletBC(Grid grid, double width, double height,
                                      Edge edge, double temperature) {
        for (Node node : grid.nodes) {
            if (isOnEdge(node, width, height, edge)) {
                node.dirichletBC = true;
                node.dirichletTemp = temperature;
                node.BC = false;
            }
        }
    }

    public static void setNeumannBC(Grid grid, double width, double height,
                                    Edge edge, double flux) {
        for (Node node : grid.nodes) {
            if (isOnEdge(node, width, height, edge)) {
                node.neumannFlux = flux;
                node.BC = false;
            }
        }
    }

    public static void clearRobinBC(Grid grid, double width, double height, Edge edge) {
        for (Node node : grid.nodes) {
            if (isOnEdge(node, width, height, edge)) {
                node.BC = false;
            }
        }
    }

    private static boolean isOnEdge(Node node, double width, double height, Edge edge) {
        double tol = 1e-10;
        return switch (edge) {
            case BOTTOM -> Math.abs(node.y) < tol;
            case TOP    -> Math.abs(node.y - height) < tol;
            case LEFT   -> Math.abs(node.x) < tol;
            case RIGHT  -> Math.abs(node.x - width) < tol;
        };
    }

    public enum Edge {
        BOTTOM, RIGHT, TOP, LEFT
    }
}
