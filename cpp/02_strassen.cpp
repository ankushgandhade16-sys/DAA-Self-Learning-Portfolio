/**
 * 02_strassen.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 2: Strassen's Divide-and-Conquer Matrix Multiplication
 * Uses contiguous 1D memory layout for cache efficiency and compares Strassen's
 * O(n^2.807) algorithm against Conventional O(n^3) Matrix Multiplication.
 */

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace std;

struct Matrix {
    int n;
    vector<long long> data;

    Matrix() : n(0) {}
    explicit Matrix(int size, long long val = 0) : n(size), data(1LL * size * size, val) {}

    inline long long& at(int r, int c) { return data[1LL * r * n + c]; }
    inline long long at(int r, int c) const { return data[1LL * r * n + c]; }

    bool operator==(const Matrix& other) const {
        return n == other.n && data == other.data;
    }
};

struct OpStats {
    long long multiplications = 0;
    long long additions = 0;
};

static void addInto(const Matrix& A, const Matrix& B, Matrix& C, OpStats* stats = nullptr) {
    const size_t total = A.data.size();
    for (size_t i = 0; i < total; ++i) C.data[i] = A.data[i] + B.data[i];
    if (stats) stats->additions += static_cast<long long>(total);
}

static void subInto(const Matrix& A, const Matrix& B, Matrix& C, OpStats* stats = nullptr) {
    const size_t total = A.data.size();
    for (size_t i = 0; i < total; ++i) C.data[i] = A.data[i] - B.data[i];
    if (stats) stats->additions += static_cast<long long>(total);
}

// Conventional O(n^3) multiplication with ikj loop order for sequential memory access
static Matrix conventionalMultiply(const Matrix& A, const Matrix& B, OpStats* stats = nullptr) {
    int n = A.n;
    Matrix C(n, 0);
    for (int i = 0; i < n; ++i) {
        const long long* aRow = &A.data[1LL * i * n];
        long long* cRow = &C.data[1LL * i * n];
        for (int k = 0; k < n; ++k) {
            long long aik = aRow[k];
            const long long* bRow = &B.data[1LL * k * n];
            for (int j = 0; j < n; ++j) {
                cRow[j] += aik * bRow[j];
            }
        }
    }
    if (stats) {
        stats->multiplications += 1LL * n * n * n;
        stats->additions += 1LL * n * n * max(0, n - 1);
    }
    return C;
}

// Core Strassen recursive step on power-of-2 square matrices
static Matrix strassenRecursive(const Matrix& A, const Matrix& B, int threshold, OpStats* stats) {
    int n = A.n;
    if (n == 1) {
        Matrix C(1, A.data[0] * B.data[0]);
        if (stats) stats->multiplications += 1;
        return C;
    }
    if (n <= threshold) {
        return conventionalMultiply(A, B, stats);
    }

    int h = n / 2;
    Matrix A11(h), A12(h), A21(h), A22(h);
    Matrix B11(h), B12(h), B21(h), B22(h);

    for (int i = 0; i < h; ++i) {
        for (int j = 0; j < h; ++j) {
            A11.at(i, j) = A.at(i, j);
            A12.at(i, j) = A.at(i, j + h);
            A21.at(i, j) = A.at(i + h, j);
            A22.at(i, j) = A.at(i + h, j + h);

            B11.at(i, j) = B.at(i, j);
            B12.at(i, j) = B.at(i, j + h);
            B21.at(i, j) = B.at(i + h, j);
            B22.at(i, j) = B.at(i + h, j + h);
        }
    }

    Matrix T1(h), T2(h);
    // 7 recursive products:
    addInto(A11, A22, T1, stats); addInto(B11, B22, T2, stats);
    Matrix M1 = strassenRecursive(T1, T2, threshold, stats);

    addInto(A21, A22, T1, stats);
    Matrix M2 = strassenRecursive(T1, B11, threshold, stats);

    subInto(B12, B22, T2, stats);
    Matrix M3 = strassenRecursive(A11, T2, threshold, stats);

    subInto(B21, B11, T2, stats);
    Matrix M4 = strassenRecursive(A22, T2, threshold, stats);

    addInto(A11, A12, T1, stats);
    Matrix M5 = strassenRecursive(T1, B22, threshold, stats);

    subInto(A21, A11, T1, stats); addInto(B11, B12, T2, stats);
    Matrix M6 = strassenRecursive(T1, T2, threshold, stats);

    subInto(A12, A22, T1, stats); addInto(B21, B22, T2, stats);
    Matrix M7 = strassenRecursive(T1, T2, threshold, stats);

    Matrix C11(h), C12(h), C21(h), C22(h);
    // C11 = M1 + M4 - M5 + M7
    addInto(M1, M4, T1, stats); subInto(T1, M5, T2, stats); addInto(T2, M7, C11, stats);
    // C12 = M3 + M5
    addInto(M3, M5, C12, stats);
    // C21 = M2 + M4
    addInto(M2, M4, C21, stats);
    // C22 = M1 - M2 + M3 + M6
    subInto(M1, M2, T1, stats); addInto(T1, M3, T2, stats); addInto(T2, M6, C22, stats);

    Matrix C(n);
    for (int i = 0; i < h; ++i) {
        for (int j = 0; j < h; ++j) {
            C.at(i, j) = C11.at(i, j);
            C.at(i, j + h) = C12.at(i, j);
            C.at(i + h, j) = C21.at(i, j);
            C.at(i + h, j + h) = C22.at(i, j);
        }
    }
    return C;
}

static int nextPowerOfTwo(int n) {
    int p = 1;
    while (p < n) p <<= 1;
    return p;
}

static Matrix strassenMultiply(const Matrix& A, const Matrix& B, int threshold = 1, OpStats* stats = nullptr) {
    int n = A.n;
    if (n == 0) return {};
    int m = nextPowerOfTwo(n);
    if (m == n) {
        return strassenRecursive(A, B, threshold, stats);
    }
    Matrix Ap(m, 0), Bp(m, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Ap.at(i, j) = A.at(i, j);
            Bp.at(i, j) = B.at(i, j);
        }
    }
    Matrix Cp = strassenRecursive(Ap, Bp, threshold, stats);
    Matrix C(n, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            C.at(i, j) = Cp.at(i, j);
        }
    }
    return C;
}

static Matrix from2D(const vector<vector<long long>>& v) {
    int n = static_cast<int>(v.size());
    Matrix M(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            M.at(i, j) = v[i][j];
    return M;
}

static void printMatrix(const string& label, const Matrix& M) {
    cout << label << " (" << M.n << "x" << M.n << "):\n";
    for (int i = 0; i < M.n; ++i) {
        cout << "  [ ";
        for (int j = 0; j < M.n; ++j) cout << setw(5) << M.at(i, j) << " ";
        cout << "]\n";
    }
}

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "STRASSEN'S MATRIX MULTIPLICATION - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    Matrix A, B;
    string desc;
    if (caseId == 1) {
        desc = "Normal Case: Standard 4x4 Dense Matrices (Power-of-2)";
        A = from2D({{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 1, 2, 3}, {4, 5, 6, 7}});
        B = from2D({{2, 0, 1, 3}, {1, 4, 2, 0}, {3, 1, 0, 2}, {0, 2, 5, 1}});
    } else if (caseId == 2) {
        desc = "Boundary Case: 1x1 Single-Element Matrix";
        A = from2D({{17}});
        B = from2D({{-4}});
    } else if (caseId == 3) {
        desc = "Special Case: Non-Power-of-2 (3x3) Requiring Zero-Padding to 4x4";
        A = from2D({{2, -1, 3}, {0, 4, 5}, {7, 2, -2}});
        B = from2D({{1, 2, 0}, {-3, 4, 1}, {2, 1, 5}});
    } else {
        desc = "Special Case: 4x4 Identity & Negative-Entry Verification";
        A = from2D({{-3, 5, 0, 2}, {4, -1, 6, -2}, {0, 8, -4, 1}, {2, 3, -1, 5}});
        B = from2D({{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}});
    }

    cout << "Description : " << desc << "\n";
    cout << "Matrix Order: n = " << A.n << " (padded power-of-2 = " << nextPowerOfTwo(A.n) << ")\n\n";
    printMatrix("Matrix A", A);
    printMatrix("Matrix B", B);

    OpStats strassenStats, convStats;
    Matrix C_strassen = strassenMultiply(A, B, 1, &strassenStats);
    Matrix C_conv = conventionalMultiply(A, B, &convStats);

    cout << "\n";
    printMatrix("Expected Output (Conventional O(n^3))", C_conv);
    printMatrix("Actual Output   (Strassen Pure D&C) ", C_strassen);

    bool ok = (C_strassen == C_conv);
    cout << "\nScalar Multiplications -> Strassen: " << strassenStats.multiplications
         << " | Conventional: " << convStats.multiplications << "\n";
    cout << "Scalar Additions       -> Strassen: " << strassenStats.additions
         << " | Conventional: " << convStats.additions << "\n";
    cout << "Verification Status    : " << (ok ? "PASS (Exact Match)" : "FAIL") << "\n";
}

static void runBenchmarks() {
    mt19937_64 rng(2026);
    uniform_int_distribution<long long> dist(-50, 50);

    const int HYBRID_THRESHOLD = 64;
    vector<int> sizes = {64, 128, 256, 512, 1024, 2048};

    cout << "BENCH_HEADER,n,strassen_ms,conventional_ms,strassen_muls,conventional_muls\n";
    for (int n : sizes) {
        Matrix A(n), B(n);
        for (size_t i = 0; i < A.data.size(); ++i) {
            A.data[i] = dist(rng);
            B.data[i] = dist(rng);
        }

        int reps = (n <= 128) ? 5 : (n <= 256 ? 3 : 1);
        double strassenMs = 0.0, convMs = 0.0;
        Matrix Cs, Cc;
        OpStats sStats, cStats;

        for (int r = 0; r < reps; ++r) {
            OpStats st;
            auto t0 = chrono::steady_clock::now();
            Cs = strassenMultiply(A, B, HYBRID_THRESHOLD, &st);
            auto t1 = chrono::steady_clock::now();
            strassenMs += chrono::duration<double, milli>(t1 - t0).count();
            if (r == 0) sStats = st;

            OpStats ct;
            auto t2 = chrono::steady_clock::now();
            Cc = conventionalMultiply(A, B, &ct);
            auto t3 = chrono::steady_clock::now();
            convMs += chrono::duration<double, milli>(t3 - t2).count();
            if (r == 0) cStats = ct;
        }
        if (!(Cs == Cc)) {
            cerr << "Verification mismatch at n=" << n << "\n";
            exit(1);
        }

        cout << fixed << setprecision(4)
             << "BENCH," << n << "," << (strassenMs / reps) << "," << (convMs / reps)
             << "," << sStats.multiplications << "," << cStats.multiplications << "\n";
    }
}

int main(int argc, char* argv[]) {
    if (argc >= 2 && string(argv[1]) == "--bench") {
        runBenchmarks();
        return 0;
    }
    if (argc >= 3 && string(argv[1]) == "--case") {
        runCase(stoi(argv[2]));
        return 0;
    }
    for (int id = 1; id <= 4; ++id) {
        runCase(id);
        cout << "\n";
    }
    return 0;
}
