# FEM Heat Transfer Solver

A 2D transient heat conduction solver using the **Finite Element Method (FEM)**, implemented in Java with a JavaFX-based animated heat map visualization.

Developed as a semester project for the _Finite Element Method_ course at AGH University of Krakow.

<!-- Nagraj animację demoHeatSource() od Play do końca → skonwertuj do GIF:
     ffmpeg -i nagranie.mov -vf "fps=15,scale=720:-1" -loop 0 docs/screenshots/demo.gif -->

![Simulation Demo](docs/screenshots/demo.gif)

---

## Features

- **2D transient heat transfer** simulation on quadrilateral meshes
- **4-node bilinear (Q4) elements** with isoparametric mapping
- **Gauss-Legendre quadrature** (1–4 points per dimension, configurable)
- **Three time integration schemes** via θ-parameter:
  - θ = 0 — Explicit Euler
  - θ = 0.5 — Crank-Nicolson
  - θ = 1 — Implicit Euler
- **Boundary conditions**: Robin (convection), Dirichlet (fixed temperature), Neumann (heat flux)
- **Volumetric heat sources** — arbitrary spatial distribution Q(x, y)
- **Dual linear solver**: Cholesky decomposition with Gauss elimination fallback
- **Parallel computation** — multithreaded local matrix assembly and row-wise system construction using Java parallel streams
- **ABAQUS-style mesh import** from text files (DC2D4 elements)
- **Programmatic mesh generation** for rectangular domains
- **Animated JavaFX heat map** with:
  - Play / Pause / Reset controls with step slider
  - Smooth sub-element temperature interpolation
  - Blue → Cyan → Green → Yellow → Red color scale
  - Mesh overlay toggle
  - BC markers (Robin, Dirichlet, Neumann)
  - Temperature legend and status bar

## Gallery

### Mixed Boundary Conditions

<!-- demoMixedBC(): Dirichlet 300°C po lewej, Robin na reszcie. Zrób 3 screeny: początek, środek, koniec -->

|                 t = 0 s                 |                  t = 100 s                  |                  t = 200 s                  |
| :-------------------------------------: | :-----------------------------------------: | :-----------------------------------------: |
| ![t0](docs/screenshots/mixed_bc_t0.png) | ![t100](docs/screenshots/mixed_bc_t100.png) | ![t200](docs/screenshots/mixed_bc_t200.png) |

<sub>Dirichlet BC (300 °C) on the left edge, Robin convection on the remaining edges. Heat propagates from left to right over time.</sub>

### Mesh Overlay with BC Markers

<!-- Ten sam demoMixedBC(), checkbox "Mesh" zaznaczony. 1 screenshot z siatką i markerami -->

![Mesh with BC Markers](docs/screenshots/mesh_overlay.png)

<sub>Mesh wireframe with boundary condition markers — 🟦 cyan circles: Robin (convection), 🟪 magenta squares: Dirichlet (fixed temperature).</sub>

## Mathematical Formulation

The solver discretizes the 2D heat equation:

$$\rho c \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T) + Q$$

using the Galerkin FEM approach with the θ-scheme for time integration:

$$\left[\frac{\mathbf{C}}{\Delta t} + \theta \mathbf{H}\right] \mathbf{T}^{n+1} = \left[\frac{\mathbf{C}}{\Delta t} - (1-\theta) \mathbf{H}\right] \mathbf{T}^n + \mathbf{P}$$

where **H** = stiffness + convection matrix, **C** = capacitance matrix, **P** = load vector.

## Project Structure

```
src/main/java/pl/edu/agh/mes/
├── Main.java                          # Entry point with demo scenarios
├── fem/
│   ├── UniversalElement.java          # Reference element shape functions & derivatives
│   ├── Jacobian.java                  # 2×2 Jacobian matrix, inverse, determinant
│   ├── LocalMatrixCalculator.java     # Element-level H, C, Hbc, P, Q matrices
│   └── Surface.java                   # Edge shape functions for boundary integrals
├── mesh/
│   ├── MeshGenerator.java             # Rectangular structured mesh generator
│   └── FileParser.java                # ABAQUS-style mesh file parser
├── model/
│   ├── GlobalData.java                # Simulation parameters (k, ρ, c, α, Δt, etc.)
│   ├── Grid.java                      # Mesh container (nodes + elements)
│   ├── Node.java                      # Node with coordinates and BC flags
│   ├── Element.java                   # Element with connectivity and local matrices
│   └── HeatSource.java                # Functional interface for Q(x, y)
├── quadrature/
│   ├── GaussLegendreTable.java        # Gauss points & weights (n = 1–4)
│   └── GaussianQuadrature.java        # Generic 1D/2D integration utility
├── solver/
│   ├── GlobalMatrixAssembler.java     # Global matrix assembly + Dirichlet BC
│   ├── LinearSolver.java              # Cholesky / Gauss elimination solver
│   ├── SimulationEngine.java          # Time-stepping loop orchestrator
│   ├── SimulationResult.java          # Temperature snapshots storage
│   └── SystemOfEquation.java          # Global H, C, P container
└── visualization/
    └── HeatMapVisualizer.java         # JavaFX animated heat map
```

## Requirements

- **Java 21+**
- **Maven 3.8+**
- **JavaFX 23+** (declared in `pom.xml`, downloaded automatically)

## Build & Run

```bash
# Compile
mvn compile

# Run the default demo (Gaussian heat source on 20×20 mesh)
mvn javafx:run
```

## Mesh File Format

The solver accepts ABAQUS-style text files. Example:

```
SimulationTime 200
SimulationStepTime 1
Conductivity 25
Alfa 300
Tot 1200
InitialTemp 100
Density 7800
SpecificHeat 700
*Node
   1,  0.0,    0.0
   2,  0.025,  0.0
   ...
*Element, type=DC2D4
   1,  1,  2,  6,  5
   ...
*BC
   1, 2, 3, 4, 5, ...
```

Sample mesh files are included:
| File | Grid | Description |
|------|------|-------------|
| `Test1_4_4.txt` | 3×3 (16 nodes) | Regular grid |
| `Test2_4_4_MixGrid.txt` | 3×3 (16 nodes) | Non-uniform (distorted) grid |
| `Test3_31_31_square.txt` | 30×30 (961 nodes) | Fine uniform grid |

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file.
