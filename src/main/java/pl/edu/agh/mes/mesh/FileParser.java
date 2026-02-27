package pl.edu.agh.mes.mesh;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.GlobalData;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.Node;

/**
 * Parses ABAQUS-style mesh definition files containing global simulation parameters,
 * node coordinates, element connectivity (DC2D4), and boundary condition node sets.
 */
public class FileParser {

    public static ParseResult parseFile(String filePath) throws IOException {
        GlobalData data = new GlobalData();
        Grid grid = new Grid();
        List<Integer> boundaryConditions = new ArrayList<>();

        try (BufferedReader br = new BufferedReader(new FileReader(filePath))) {
            String line;
            boolean nodeSection = false;
            boolean elementSection = false;
            boolean bcSection = false;

            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty()) continue;

                if (line.startsWith("*Node")) {
                    nodeSection = true; elementSection = false; bcSection = false;
                    continue;
                } else if (line.startsWith("*Element")) {
                    nodeSection = false; elementSection = true; bcSection = false;
                    continue;
                } else if (line.startsWith("*BC")) {
                    nodeSection = false; elementSection = false; bcSection = true;
                    continue;
                }

                if (!nodeSection && !elementSection && !bcSection) {
                    parseGlobalParameter(line, data);
                } else if (nodeSection) {
                    Node node = parseNode(line);
                    if (node != null) grid.nodes.add(node);
                } else if (elementSection) {
                    Element element = parseElement(line);
                    if (element != null) grid.elements.add(element);
                } else {
                    for (String s : line.split(",")) {
                        s = s.trim();
                        if (!s.isEmpty()) boundaryConditions.add(Integer.parseInt(s));
                    }
                }
            }
        }

        grid.nN = grid.nodes.size();
        grid.nE = grid.elements.size();
        data.setnN(grid.nN);
        data.setnE(grid.nE);

        for (int bcNodeId : boundaryConditions) {
            if (bcNodeId >= 1 && bcNodeId <= grid.nodes.size()) {
                grid.nodes.get(bcNodeId - 1).BC = true;
            }
        }

        return new ParseResult(data, grid, boundaryConditions);
    }

    private static void parseGlobalParameter(String line, GlobalData data) {
        String[] parts = line.trim().split("\\s+");
        if (parts.length < 2) return;

        String key = parts[0];
        String lastToken = parts[parts.length - 1];
        double value;
        try {
            value = Double.parseDouble(lastToken);
        } catch (NumberFormatException e) {
            return;
        }

        switch (key) {
            case "SimulationTime"    -> data.setSimulationTime(value);
            case "SimulationStepTime" -> data.setSimulationStepTime(value);
            case "Conductivity"      -> data.setConductivity(value);
            case "Alfa"              -> data.setAlpha(value);
            case "Tot"               -> data.setAmbientTemp(value);
            case "InitialTemp"       -> data.setInitialTemp(value);
            case "Density"           -> data.setDensity(value);
            case "SpecificHeat"      -> data.setSpecificHeat(value);
            case "Nodes"             -> data.setnN((int) value);
            case "Elements"          -> data.setnE((int) value);
        }
    }

    private static Node parseNode(String line) {
        String[] parts = line.split(",");
        if (parts.length < 3) return null;
        double x = Double.parseDouble(parts[1].trim());
        double y = Double.parseDouble(parts[2].trim());
        return new Node(x, y);
    }

    private static Element parseElement(String line) {
        String[] parts = line.split(",");
        if (parts.length < 5) return null;
        Element e = new Element();
        for (int i = 1; i <= 4; i++) {
            e.nodeIds[i - 1] = Integer.parseInt(parts[i].trim());
        }
        return e;
    }

    public static class ParseResult {
        public final GlobalData globalData;
        public final Grid grid;
        public final List<Integer> boundaryConditions;

        public ParseResult(GlobalData gd, Grid g, List<Integer> bc) {
            this.globalData = gd;
            this.grid = g;
            this.boundaryConditions = bc;
        }
    }
}
