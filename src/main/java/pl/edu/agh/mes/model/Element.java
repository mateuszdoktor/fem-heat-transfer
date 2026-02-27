package pl.edu.agh.mes.model;

/**
 * Represents a single 4-node quadrilateral finite element, storing node connectivity
 * and element-level matrices (H, C, Hbc) and vectors (P, Q) computed during
 * local matrix calculation.
 */
public class Element {
    public int[] nodeIds = new int[4];

    public double[][] localH;
    public double[][] localHbc;
    public double[] localP;
    public double[][] localC;
    public double[] localQ;

    public double[][] dNdx;
    public double[][] dNdy;

    public Element() {
        // Local matrices are initialized by LocalMatrixCalculator
    }
}
