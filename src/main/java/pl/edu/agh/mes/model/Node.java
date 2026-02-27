package pl.edu.agh.mes.model;

/**
 * Represents a mesh node with physical coordinates (x, y) and boundary condition flags.
 * Supports Robin (convection), Dirichlet (fixed temperature), and Neumann (heat flux)
 * boundary conditions.
 */
public class Node {
    public double x, y;

    public boolean BC;
    public boolean dirichletBC = false;
    public double dirichletTemp = 0;
    public double neumannFlux = 0;

    public Node(double x, double y) {
        this.x = x;
        this.y = y;
        this.BC = false;
    }

    public Node(double x, double y, boolean BC) {
        this.x = x;
        this.y = y;
        this.BC = BC;
    }

    public boolean hasAnyBC() {
        return BC || dirichletBC || neumannFlux != 0;
    }
}
