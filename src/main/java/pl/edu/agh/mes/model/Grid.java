package pl.edu.agh.mes.model;

import java.util.ArrayList;
import java.util.List;

/**
 * Finite element mesh containing a list of {@link Node}s and {@link Element}s,
 * with their total counts.
 */
public class Grid {
    public int nN;
    public int nE;
    public List<Node> nodes = new ArrayList<>();
    public List<Element> elements = new ArrayList<>();
}
