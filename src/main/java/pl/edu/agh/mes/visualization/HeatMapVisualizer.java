package pl.edu.agh.mes.visualization;

import javafx.animation.Animation;
import javafx.animation.KeyFrame;
import javafx.animation.Timeline;
import javafx.application.Application;
import javafx.geometry.Insets;
import javafx.geometry.Pos;
import javafx.scene.Scene;
import javafx.scene.canvas.Canvas;
import javafx.scene.canvas.GraphicsContext;
import javafx.scene.control.Button;
import javafx.scene.control.CheckBox;
import javafx.scene.control.Label;
import javafx.scene.control.Slider;
import javafx.scene.layout.HBox;
import javafx.scene.layout.VBox;
import javafx.scene.paint.Color;
import javafx.scene.text.Font;
import javafx.stage.Stage;
import javafx.util.Duration;
import pl.edu.agh.mes.fem.UniversalElement;
import pl.edu.agh.mes.model.Element;
import pl.edu.agh.mes.model.Grid;
import pl.edu.agh.mes.model.Node;
import pl.edu.agh.mes.solver.SimulationResult;

/**
 * JavaFX application that renders an animated heat map of the FEM simulation results.
 * Features include play/pause/reset controls, a step slider, sub-element temperature
 * interpolation for smooth rendering, a color legend, mesh overlay toggle, and
 * boundary condition markers (Robin / Dirichlet / Neumann).
 */
public class HeatMapVisualizer extends Application {

    private static Grid meshGrid;
    private static SimulationResult simResult;

    private static final int CANVAS_W = 800;
    private static final int CANVAS_H = 700;
    private static final int LEGEND_W = 140;
    private static final int PAD = 50;

    private Canvas canvas;
    private Canvas legendCanvas;
    private Label infoLabel;
    private Slider stepSlider;
    private CheckBox showMeshCB;
    private int currentStep = 0;
    private Timeline animation;

    private double globalTMin, globalTMax;
    private int subdivisions;

    public static void show(Grid grid, SimulationResult result) {
        meshGrid = grid;
        simResult = result;
        Application.launch(HeatMapVisualizer.class);
    }

    @Override
    public void start(Stage stage) {
        globalTMin = simResult.getGlobalMin();
        globalTMax = simResult.getGlobalMax();
        subdivisions = meshGrid.nE > 200 ? 3 : meshGrid.nE > 50 ? 5 : 10;

        stage.setTitle("FEM Heat Transfer – Visualization");

        canvas = new Canvas(CANVAS_W, CANVAS_H);
        legendCanvas = new Canvas(LEGEND_W, CANVAS_H);

        infoLabel = new Label();
        infoLabel.setFont(Font.font("Monospaced", 14));
        infoLabel.setPadding(new Insets(0, 0, 5, 0));

        int maxStep = simResult.getStepCount() - 1;
        stepSlider = new Slider(0, maxStep, 0);
        stepSlider.setPrefWidth(300);
        stepSlider.setBlockIncrement(1);
        stepSlider.setSnapToTicks(true);
        stepSlider.valueProperty().addListener((obs, oldV, newV) -> {
            currentStep = newV.intValue();
            render();
        });

        Button playBtn  = new Button("\u25B6 Play");
        Button pauseBtn = new Button("\u23F8 Pause");
        Button resetBtn = new Button("\u23EE Reset");

        animation = new Timeline(new KeyFrame(Duration.millis(400), e -> {
            if (currentStep < maxStep) {
                currentStep++;
                stepSlider.setValue(currentStep);
            } else {
                animation.stop();
            }
        }));
        animation.setCycleCount(Animation.INDEFINITE);

        playBtn.setOnAction(e -> animation.play());
        pauseBtn.setOnAction(e -> animation.stop());
        resetBtn.setOnAction(e -> {
            animation.stop();
            currentStep = 0;
            stepSlider.setValue(0);
        });

        showMeshCB = new CheckBox("Mesh");
        showMeshCB.setSelected(true);
        showMeshCB.setOnAction(e -> render());

        HBox controls = new HBox(10,
                playBtn, pauseBtn, resetBtn,
                new Label("Step:"), stepSlider, showMeshCB
        );
        controls.setAlignment(Pos.CENTER_LEFT);
        controls.setPadding(new Insets(8));

        HBox canvasRow = new HBox(canvas, legendCanvas);
        canvasRow.setPadding(new Insets(5, 10, 0, 10));

        VBox root = new VBox(infoLabel, canvasRow, controls);
        root.setPadding(new Insets(10));

        Scene scene = new Scene(root);
        stage.setScene(scene);
        stage.setResizable(false);
        stage.sizeToScene();
        stage.show();

        render();
    }


    private void render() {
        GraphicsContext gc = canvas.getGraphicsContext2D();
        double[] temps = simResult.getSnapshots().get(currentStep);

        gc.setFill(Color.gray(0.95));
        gc.fillRect(0, 0, CANVAS_W, CANVAS_H);

        double xMin = Double.MAX_VALUE, xMax = -Double.MAX_VALUE;
        double yMin = Double.MAX_VALUE, yMax = -Double.MAX_VALUE;
        for (Node n : meshGrid.nodes) {
            xMin = Math.min(xMin, n.x); xMax = Math.max(xMax, n.x);
            yMin = Math.min(yMin, n.y); yMax = Math.max(yMax, n.y);
        }

        double drawW = CANVAS_W - 2.0 * PAD;
        double drawH = CANVAS_H - 2.0 * PAD;
        double scaleX = drawW / Math.max(xMax - xMin, 1e-10);
        double scaleY = drawH / Math.max(yMax - yMin, 1e-10);
        double scale = Math.min(scaleX, scaleY);
        double offX = PAD + (drawW - (xMax - xMin) * scale) / 2.0;
        double offY = PAD + (drawH - (yMax - yMin) * scale) / 2.0;

        for (Element elem : meshGrid.elements) {
            renderElement(gc, elem, temps, xMin, yMin, scale, offX, offY);
        }

        if (showMeshCB.isSelected()) {
            gc.setStroke(Color.gray(0.15, 0.35));
            gc.setLineWidth(0.6);
            for (Element elem : meshGrid.elements) {
                drawElementOutline(gc, elem, xMin, yMin, scale, offX, offY);
            }
            drawBCMarkers(gc, xMin, yMin, scale, offX, offY);
        }

        double stepMin = Double.MAX_VALUE, stepMax = -Double.MAX_VALUE;
        for (double t : temps) {
            stepMin = Math.min(stepMin, t);
            stepMax = Math.max(stepMax, t);
        }

        infoLabel.setText(String.format(
                "  Step %d / %d  |  Time = %.1f s  |  Tmin = %.2f °C  |  Tmax = %.2f °C",
                currentStep + 1, simResult.getStepCount(),
                simResult.getTimes().get(currentStep), stepMin, stepMax));

        renderLegend();
    }

    private void renderElement(GraphicsContext gc, Element elem, double[] temps,
                               double xMin, double yMin, double scale, double offX, double offY) {
        Node[] nodes = new Node[4];
        double[] T = new double[4];
        for (int i = 0; i < 4; i++) {
            nodes[i] = meshGrid.nodes.get(elem.nodeIds[i] - 1);
            T[i] = temps[elem.nodeIds[i] - 1];
        }

        int sub = subdivisions;
        double step = 2.0 / sub;

        for (int row = 0; row < sub; row++) {
            for (int col = 0; col < sub; col++) {
                double ksi0 = -1 + col * step;
                double eta0 = -1 + row * step;
                double ksi1 = ksi0 + step;
                double eta1 = eta0 + step;

                double[] Nc = UniversalElement.shapeFunctions((ksi0 + ksi1) / 2, (eta0 + eta1) / 2);
                double temp = 0;
                for (int k = 0; k < 4; k++) temp += Nc[k] * T[k];

                double[][] ref = {{ksi0, eta0}, {ksi1, eta0}, {ksi1, eta1}, {ksi0, eta1}};
                double[] px = new double[4];
                double[] py = new double[4];
                for (int c = 0; c < 4; c++) {
                    double[] N = UniversalElement.shapeFunctions(ref[c][0], ref[c][1]);
                    double physX = 0, physY = 0;
                    for (int k = 0; k < 4; k++) {
                        physX += N[k] * nodes[k].x;
                        physY += N[k] * nodes[k].y;
                    }
                    px[c] = offX + (physX - xMin) * scale;
                    py[c] = CANVAS_H - (offY + (physY - yMin) * scale);
                }

                gc.setFill(temperatureToColor(temp));
                gc.fillPolygon(px, py, 4);
            }
        }
    }

    private void drawElementOutline(GraphicsContext gc, Element elem,
                                    double xMin, double yMin, double scale, double offX, double offY) {
        double[] px = new double[4];
        double[] py = new double[4];
        for (int i = 0; i < 4; i++) {
            Node n = meshGrid.nodes.get(elem.nodeIds[i] - 1);
            px[i] = offX + (n.x - xMin) * scale;
            py[i] = CANVAS_H - (offY + (n.y - yMin) * scale);
        }
        gc.strokePolygon(px, py, 4);
    }


    private void drawBCMarkers(GraphicsContext gc, double xMin, double yMin,
                               double scale, double offX, double offY) {
        double r = 3.0;
        for (Node node : meshGrid.nodes) {
            double sx = offX + (node.x - xMin) * scale;
            double sy = CANVAS_H - (offY + (node.y - yMin) * scale);

            if (node.dirichletBC) {
                gc.setFill(Color.MAGENTA);
                gc.fillRect(sx - r, sy - r, r * 2, r * 2);
            } else if (node.neumannFlux != 0) {
                gc.setFill(Color.ORANGE);
                double[] px = {sx, sx - r, sx + r};
                double[] py = {sy - r * 1.3, sy + r, sy + r};
                gc.fillPolygon(px, py, 3);
            } else if (node.BC) {
                gc.setFill(Color.CYAN);
                gc.fillOval(sx - r, sy - r, r * 2, r * 2);
            }
        }
    }


    private void renderLegend() {
        GraphicsContext gc = legendCanvas.getGraphicsContext2D();
        double w = legendCanvas.getWidth();
        double h = legendCanvas.getHeight();
        gc.setFill(Color.gray(0.95));
        gc.fillRect(0, 0, w, h);

        double barX = 15, barW = 25;
        double barTop = PAD;
        double barBot = h - PAD;
        double barH = barBot - barTop;

        for (int y = 0; y < (int) barH; y++) {
            double ratio = 1.0 - (double) y / barH;
            double temp = globalTMin + ratio * (globalTMax - globalTMin);
            gc.setFill(temperatureToColor(temp));
            gc.fillRect(barX, barTop + y, barW, 1);
        }

        gc.setStroke(Color.BLACK);
        gc.setLineWidth(1);
        gc.strokeRect(barX, barTop, barW, barH);

        gc.setFill(Color.BLACK);
        gc.setFont(Font.font("Monospaced", 11));
        int labels = 6;
        for (int i = 0; i <= labels; i++) {
            double ratio = 1.0 - (double) i / labels;
            double temp = globalTMin + ratio * (globalTMax - globalTMin);
            double y = barTop + (double) i / labels * barH;
            gc.fillText(String.format("%.1f", temp), barX + barW + 6, y + 4);
        }

        gc.setFont(Font.font("SansSerif", 12));
        gc.fillText("T [\u00B0C]", barX, barTop - 12);
    }


    private Color temperatureToColor(double temp) {
        double range = globalTMax - globalTMin;
        if (range < 1e-10) return Color.LIME;

        double t = Math.max(0, Math.min(1, (temp - globalTMin) / range));

        if (t < 0.25) {
            double s = t / 0.25;
            return Color.color(0, s, 1);
        } else if (t < 0.5) {
            double s = (t - 0.25) / 0.25;
            return Color.color(0, 1, 1 - s);
        } else if (t < 0.75) {
            double s = (t - 0.5) / 0.25;
            return Color.color(s, 1, 0);
        } else {
            double s = (t - 0.75) / 0.25;
            return Color.color(1, 1 - s, 0);
        }
    }
}
