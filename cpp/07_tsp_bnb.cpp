/**
 * 07_tsp_bnb.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 7: Traveling Salesperson Problem (Least-Cost Branch-and-Bound)
 * Implements state-space search with Reduced Cost Matrix lower bounding and
 * best-first priority queue pruning, compared against Exhaustive Permutation Brute Force.
 */

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <random>
#include <string>
#include <vector>

using namespace std;

const long long INF = numeric_limits<long long>::max() / 4;

struct TSPResult {
    bool feasible = false;
    long long minCost = INF;
    vector<int> tour;
    long long nodesExplored = 0;
    long long nodesPruned = 0;
};

struct BnBNode {
    vector<vector<long long>> reducedMatrix;
    vector<int> path;
    long long cost;
    int vertex;
    int level;

    bool operator>(const BnBNode& other) const {
        if (cost != other.cost) return cost > other.cost;
        return level < other.level; // Prefer deeper nodes on tie for faster incumbent
    }
};

// Reduce each row and column so every row/column has a 0 (unless all INF)
static long long reduceMatrix(vector<vector<long long>>& mat) {
    int n = static_cast<int>(mat.size());
    long long reduction = 0;

    // Row reduction
    for (int i = 0; i < n; ++i) {
        long long rowMin = INF;
        for (int j = 0; j < n; ++j) {
            if (mat[i][j] < rowMin) rowMin = mat[i][j];
        }
        if (rowMin > 0 && rowMin < INF) {
            reduction += rowMin;
            for (int j = 0; j < n; ++j) {
                if (mat[i][j] < INF) mat[i][j] -= rowMin;
            }
        }
    }

    // Column reduction
    for (int j = 0; j < n; ++j) {
        long long colMin = INF;
        for (int i = 0; i < n; ++i) {
            if (mat[i][j] < colMin) colMin = mat[i][j];
        }
        if (colMin > 0 && colMin < INF) {
            reduction += colMin;
            for (int i = 0; i < n; ++i) {
                if (mat[i][j] < INF) mat[i][j] -= colMin;
            }
        }
    }
    return reduction;
}

// Primary: Least-Cost Branch and Bound TSP
static TSPResult solveTSPBranchAndBound(const vector<vector<long long>>& costMatrix) {
    int n = static_cast<int>(costMatrix.size());
    TSPResult res;
    if (n == 0) return res;
    if (n == 1) {
        res.feasible = true;
        res.minCost = 0;
        res.tour = {0, 0};
        res.nodesExplored = 1;
        return res;
    }

    BnBNode root;
    root.reducedMatrix = costMatrix;
    for (int i = 0; i < n; ++i) root.reducedMatrix[i][i] = INF;
    root.cost = reduceMatrix(root.reducedMatrix);
    root.path = {0};
    root.vertex = 0;
    root.level = 0;

    priority_queue<BnBNode, vector<BnBNode>, greater<BnBNode>> pq;
    pq.push(move(root));

    while (!pq.empty()) {
        BnBNode cur = pq.top();
        pq.pop();

        if (cur.cost >= res.minCost) {
            ++res.nodesPruned;
            continue;
        }
        ++res.nodesExplored;

        int u = cur.vertex;
        if (cur.level == n - 1) {
            // Return to start vertex 0
            long long returnCost = costMatrix[u][0];
            if (returnCost < INF) {
                long long totalTourCost = 0;
                bool ok = true;
                for (int k = 0; k + 1 < n; ++k) {
                    long long w = costMatrix[cur.path[k]][cur.path[k + 1]];
                    if (w >= INF) { ok = false; break; }
                    totalTourCost += w;
                }
                if (ok) {
                    totalTourCost += returnCost;
                    if (totalTourCost < res.minCost) {
                        res.feasible = true;
                        res.minCost = totalTourCost;
                        res.tour = cur.path;
                        res.tour.push_back(0);
                    }
                }
            }
            continue;
        }

        vector<bool> visited(n, false);
        for (int v : cur.path) visited[v] = true;

        for (int v = 0; v < n; ++v) {
            if (!visited[v] && cur.reducedMatrix[u][v] < INF) {
                BnBNode child;
                child.reducedMatrix = cur.reducedMatrix;
                for (int k = 0; k < n; ++k) {
                    child.reducedMatrix[u][k] = INF;
                    child.reducedMatrix[k][v] = INF;
                }
                child.reducedMatrix[v][0] = INF; // Prevent premature subtour back to 0

                long long edgeReduced = cur.reducedMatrix[u][v];
                long long red = reduceMatrix(child.reducedMatrix);
                child.cost = cur.cost + edgeReduced + red;

                if (child.cost < res.minCost) {
                    child.path = cur.path;
                    child.path.push_back(v);
                    child.vertex = v;
                    child.level = cur.level + 1;
                    pq.push(move(child));
                } else {
                    ++res.nodesPruned;
                }
            }
        }
    }
    return res;
}

// Alternative: Straightforward Permutation Brute-Force TSP O((n-1)!)
static TSPResult solveTSPBruteForce(const vector<vector<long long>>& costMatrix) {
    int n = static_cast<int>(costMatrix.size());
    TSPResult res;
    if (n == 0) return res;
    if (n == 1) {
        res.feasible = true;
        res.minCost = 0;
        res.tour = {0, 0};
        res.nodesExplored = 1;
        return res;
    }

    vector<int> perm;
    for (int i = 1; i < n; ++i) perm.push_back(i);

    do {
        ++res.nodesExplored;
        long long total = costMatrix[0][perm[0]];
        if (total >= INF) continue;
        bool valid = true;
        for (size_t i = 0; i + 1 < perm.size(); ++i) {
            long long w = costMatrix[perm[i]][perm[i + 1]];
            if (w >= INF) { valid = false; break; }
            total += w;
        }
        if (!valid) continue;
        long long back = costMatrix[perm.back()][0];
        if (back >= INF) continue;
        total += back;

        if (total < res.minCost) {
            res.feasible = true;
            res.minCost = total;
            res.tour = {0};
            res.tour.insert(res.tour.end(), perm.begin(), perm.end());
            res.tour.push_back(0);
        }
    } while (next_permutation(perm.begin(), perm.end()));

    return res;
}

static void printTour(const vector<int>& tour) {
    for (size_t i = 0; i < tour.size(); ++i) {
        cout << char('A' + tour[i]) << (i + 1 < tour.size() ? " -> " : "");
    }
    cout << "\n";
}

static void printCostMatrix(const vector<vector<long long>>& M) {
    int n = static_cast<int>(M.size());
    cout << "Cost Matrix (" << n << "x" << n << "):\n     ";
    for (int j = 0; j < n; ++j) cout << setw(5) << char('A' + j);
    cout << "\n";
    for (int i = 0; i < n; ++i) {
        cout << "  " << char('A' + i) << ": ";
        for (int j = 0; j < n; ++j) {
            if (M[i][j] >= INF) cout << setw(5) << "INF";
            else cout << setw(5) << M[i][j];
        }
        cout << "\n";
    }
}

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "TSP BRANCH-AND-BOUND (vs BRUTE FORCE) - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    vector<vector<long long>> M;
    string desc;
    if (caseId == 1) {
        desc = "Normal Case: Classic 5-City Asymmetric Directed Cost Matrix";
        M = {
            {INF, 20,  30,  10,  11},
            {15,  INF, 16,  4,   2 },
            {3,   5,   INF, 2,   4 },
            {19,  6,   18,  INF, 3 },
            {16,  4,   7,   16,  INF}
        };
    } else if (caseId == 2) {
        desc = "Boundary Case: Minimal 2-City Round Trip Graph";
        M = {
            {INF, 14},
            {23, INF}
        };
    } else if (caseId == 3) {
        desc = "Special Case: Disconnected Graph (No Valid Hamiltonian Tour)";
        M = {
            {INF, 10,  INF, 12},
            {10,  INF, INF, 8 },
            {INF, INF, INF, INF},
            {12,  8,   INF, INF}
        };
    } else {
        desc = "Special Case: 6-City Asymmetric Graph Demonstrating Heavy Pruning";
        M = {
            {INF, 12,  29,  22,  13,  24},
            {12,  INF, 19,  3,   25,  6 },
            {29,  19,  INF, 21,  23,  28},
            {22,  3,   21,  INF, 4,   5 },
            {13,  25,  23,  4,   INF, 16},
            {24,  6,   28,  5,   16,  INF}
        };
    }

    cout << "Description: " << desc << "\n\n";
    printCostMatrix(M);

    TSPResult bf = solveTSPBruteForce(M);
    TSPResult bnb = solveTSPBranchAndBound(M);

    cout << "\n--- Results ---\n";
    if (!bf.feasible && !bnb.feasible) {
        cout << "Expected (Brute Force)    : NO VALID TOUR\n";
        cout << "Actual (Branch-and-Bound) : NO VALID TOUR (Nodes explored=" << bnb.nodesExplored << ")\n";
        cout << "Verification Status       : PASS (Infeasible Graph Handled)\n";
    } else {
        cout << "Expected Min Cost (Brute Force) : " << bf.minCost << " | Tour: "; printTour(bf.tour);
        cout << "Actual Min Cost (Branch & Bound): " << bnb.minCost << " | Tour: "; printTour(bnb.tour);
        cout << "Brute-Force Tours Evaluated     : " << bf.nodesExplored << "\n";
        cout << "B&B State-Space Nodes Explored  : " << bnb.nodesExplored
             << " | Pruned: " << bnb.nodesPruned << "\n";
        bool ok = (bf.feasible == bnb.feasible && bf.minCost == bnb.minCost);
        cout << "Verification Status             : " << (ok ? "PASS (Optimal Match)" : "FAIL") << "\n";
    }
}

static void runBenchmarks() {
    mt19937 rng(2026);
    uniform_int_distribution<long long> wDist(5, 95);
    vector<int> sizes = {4, 5, 6, 7, 8, 9, 10, 11, 12};

    cout << "BENCH_HEADER,n,bnb_ms,brute_force_ms,bnb_nodes,bf_tours\n";
    for (int n : sizes) {
        vector<vector<long long>> M(n, vector<long long>(n, INF));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                if (i != j) M[i][j] = wDist(rng);
            }
        }

        int reps = (n <= 8) ? 5 : 1;
        double bnbMs = 0.0, bfMs = 0.0;
        TSPResult bnbRes, bfRes;

        for (int r = 0; r < reps; ++r) {
            auto t0 = chrono::steady_clock::now();
            bnbRes = solveTSPBranchAndBound(M);
            auto t1 = chrono::steady_clock::now();
            bnbMs += chrono::duration<double, milli>(t1 - t0).count();

            auto t2 = chrono::steady_clock::now();
            bfRes = solveTSPBruteForce(M);
            auto t3 = chrono::steady_clock::now();
            bfMs += chrono::duration<double, milli>(t3 - t2).count();
        }
        if (bnbRes.minCost != bfRes.minCost) {
            cerr << "Optimal cost mismatch at n=" << n << "\n";
            exit(1);
        }

        cout << fixed << setprecision(4)
             << "BENCH," << n << "," << (bnbMs / reps) << "," << (bfMs / reps)
             << "," << bnbRes.nodesExplored << "," << bfRes.nodesExplored << "\n";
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
