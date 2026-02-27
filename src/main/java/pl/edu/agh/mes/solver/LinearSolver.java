package pl.edu.agh.mes.solver;

import java.util.stream.IntStream;

/**
 * Dense direct linear system solver with dual strategy:
 * <ol>
 *   <li><b>Cholesky decomposition</b> (LLᵀ) — attempted first for symmetric positive-definite systems</li>
 *   <li><b>Gauss elimination with partial pivoting</b> — fallback for general matrices</li>
 * </ol>
 * Row elimination is parallelized for large systems (n &gt; {@value PARALLEL_GAUSS_THRESHOLD}).
 */
public class LinearSolver {

    /** Minimum matrix size to use parallel Gauss elimination */
    private static final int PARALLEL_GAUSS_THRESHOLD = 200;

    public static double[] solve(double[][] A, double[] b) {
        final int n = b.length;
        if (A.length != n) throw new IllegalArgumentException();
        for (int i = 0; i < n; i++) {
            if (A[i].length != n) throw new IllegalArgumentException();
        }

        final double symTol = 1e-10;
        final double pdTol = 1e-14;

        // Cholesky decomposition
        boolean choleskyOk = true;
        double[][] L = new double[n][n];
        for (int i = 0; i < n && choleskyOk; i++) {
            for (int j = 0; j <= i; j++) {
                if (Math.abs(A[i][j] - A[j][i]) > symTol) {
                    choleskyOk = false;
                    break;
                }

                double sum = A[i][j];
                for (int k = 0; k < j; k++) {
                    sum -= L[i][k] * L[j][k];
                }

                if (i == j) {
                    if (sum <= pdTol) {
                        choleskyOk = false;
                        break;
                    }
                    L[i][j] = Math.sqrt(sum);
                } else {
                    double denom = L[j][j];
                    if (Math.abs(denom) < pdTol) {
                        choleskyOk = false;
                        break;
                    }
                    L[i][j] = sum / denom;
                }
            }
        }

        if (choleskyOk) {
            double[] y = new double[n];
            for (int i = 0; i < n; i++) {
                double sum = b[i];
                for (int k = 0; k < i; k++) {
                    sum -= L[i][k] * y[k];
                }
                double denom = L[i][i];
                if (Math.abs(denom) < pdTol) throw new ArithmeticException();
                y[i] = sum / denom;
            }

            double[] x = new double[n];
            for (int i = n - 1; i >= 0; i--) {
                double sum = y[i];
                for (int k = i + 1; k < n; k++) {
                    sum -= L[k][i] * x[k];
                }
                double denom = L[i][i];
                if (Math.abs(denom) < pdTol) throw new ArithmeticException();
                x[i] = sum / denom;
            }
            return x;
        }

        // Fallback: Gauss elimination with partial pivoting
        double[][] M = new double[n][n + 1];
        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, M[i], 0, n);
            M[i][n] = b[i];
        }

        for (int i = 0; i < n; i++) {
            int maxRow = i;
            double maxVal = Math.abs(M[i][i]);
            for (int r = i + 1; r < n; r++) {
                double v = Math.abs(M[r][i]);
                if (v > maxVal) {
                    maxVal = v;
                    maxRow = r;
                }
            }
            if (maxRow != i) {
                double[] tmp = M[i];
                M[i] = M[maxRow];
                M[maxRow] = tmp;
            }

            double pivot = M[i][i];
            if (Math.abs(pivot) < 1e-12) {
                throw new ArithmeticException("Zero pivot in Gauss elimination");
            }

            for (int j = i; j <= n; j++)
                M[i][j] /= pivot;

            // Parallel row elimination for large systems
            final int col = i;
            if (n > PARALLEL_GAUSS_THRESHOLD) {
                IntStream.range(col + 1, n).parallel().forEach(k -> {
                    double factor = M[k][col];
                    for (int j = col; j <= n; j++)
                        M[k][j] -= factor * M[col][j];
                });
            } else {
                for (int k = i + 1; k < n; k++) {
                    double factor = M[k][i];
                    for (int j = i; j <= n; j++)
                        M[k][j] -= factor * M[i][j];
                }
            }
        }

        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            x[i] = M[i][n];
            for (int j = i + 1; j < n; j++)
                x[i] -= M[i][j] * x[j];
        }

        return x;
    }
}
