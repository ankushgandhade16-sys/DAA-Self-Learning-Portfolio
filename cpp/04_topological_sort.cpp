/**
 * 04_topological_sort.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 4: Topological Sorting using DFS (Decrease-and-Conquer)
 * Implements 3-color DFS Topological Sort with Cycle Detection and compares
 * it against Kahn's Algorithm (Source-Removal / In-Degree BFS).
 */

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <queue>
#include <random>
#include <string>
#include <utility>
#include <vector>

using namespace std;

struct TopoResult {
    bool hasCycle = false;
    vector<int> order;
    vector<int> popOrder; // DFS finish order before reversal
};

static bool dfsVisit(int u, const vector<vector<int>>& adj, vector<int>& state,
                     vector<int>& finishOrder) {
    state[u] = 1; // VISITING (on recursion stack)
    for (int v : adj[u]) {
        if (state[v] == 1) return false; // Back-edge -> cycle found
        if (state[v] == 0) {
            if (!dfsVisit(v, adj, state, finishOrder)) return false;
        }
    }
    state[u] = 2; // VISITED
    finishOrder.push_back(u);
    return true;
}

// Primary: DFS-Based Topological Sorting O(V + E)
static TopoResult topologicalSortDFS(int V, const vector<vector<int>>& adj) {
    TopoResult res;
    vector<int> state(V, 0);
    vector<int> finishOrder;
    finishOrder.reserve(V);

    for (int i = 0; i < V; ++i) {
        if (state[i] == 0) {
            if (!dfsVisit(i, adj, state, finishOrder)) {
                res.hasCycle = true;
                return res;
            }
        }
    }
    res.popOrder = finishOrder;
    reverse(finishOrder.begin(), finishOrder.end());
    res.order = move(finishOrder);
    return res;
}

// Alternative: Kahn's Source-Removal Algorithm (In-degree BFS) O(V + E)
static TopoResult topologicalSortKahns(int V, const vector<vector<int>>& adj) {
    TopoResult res;
    vector<int> indeg(V, 0);
    for (int u = 0; u < V; ++u) {
        for (int v : adj[u]) ++indeg[v];
    }

    queue<int> q;
    for (int i = 0; i < V; ++i) {
        if (indeg[i] == 0) q.push(i);
    }

    res.order.reserve(V);
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        res.order.push_back(u);
        for (int v : adj[u]) {
            if (--indeg[v] == 0) q.push(v);
        }
    }

    if (static_cast<int>(res.order.size()) != V) {
        res.hasCycle = true;
        res.order.clear();
    }
    return res;
}

static bool isValidTopologicalOrder(int V, const vector<vector<int>>& adj, const vector<int>& order) {
    if (static_cast<int>(order.size()) != V) return false;
    vector<int> pos(V, -1);
    for (int i = 0; i < V; ++i) pos[order[i]] = i;
    for (int u = 0; u < V; ++u) {
        if (pos[u] == -1) return false;
        for (int v : adj[u]) {
            if (pos[u] >= pos[v]) return false;
        }
    }
    return true;
}

static void printOrderWithNames(const vector<int>& order, const vector<string>& names) {
    for (size_t i = 0; i < order.size(); ++i) {
        cout << names[order[i]] << (i + 1 < order.size() ? " -> " : "");
    }
    cout << "\n";
}

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "TOPOLOGICAL SORTING (DFS vs KAHN'S) - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    if (caseId == 1) {
        cout << "Description: Normal Case - University Course Prerequisite DAG (7 Courses)\n";
        vector<string> names = {"CS101", "MATH1", "DSA", "OS", "DBMS", "DAA", "ML"};
        int V = static_cast<int>(names.size());
        vector<pair<int, int>> edges = {
            {0, 2}, {1, 2}, {2, 3}, {2, 4}, {2, 5}, {3, 5}, {4, 6}, {5, 6}
        };
        vector<vector<int>> adj(V);
        for (auto [u, v] : edges) adj[u].push_back(v);

        cout << "Vertices: " << V << " | Edges: " << edges.size() << "\n";
        auto dfsRes = topologicalSortDFS(V, adj);
        auto kahnRes = topologicalSortKahns(V, adj);

        cout << "DFS Finish (Pop) Order : ";
        printOrderWithNames(dfsRes.popOrder, names);
        cout << "DFS Topological Order  : ";
        printOrderWithNames(dfsRes.order, names);
        cout << "Kahn's Source-Removal  : ";
        printOrderWithNames(kahnRes.order, names);

        bool ok = !dfsRes.hasCycle && !kahnRes.hasCycle &&
                  isValidTopologicalOrder(V, adj, dfsRes.order) &&
                  isValidTopologicalOrder(V, adj, kahnRes.order);
        cout << "Prerequisite Validity  : " << (ok ? "PASS (Both Orders Valid)" : "FAIL") << "\n";
    } else if (caseId == 2) {
        cout << "Description: Boundary Case - Disconnected Multi-Component Forest & Isolated Vertices\n";
        vector<string> names = {"V0", "V1", "V2", "V3", "V4", "V5"};
        int V = 6;
        vector<vector<int>> adj(V);
        adj[0].push_back(1);
        adj[2].push_back(3);
        // V4 and V5 are isolated vertices (in-degree = 0, out-degree = 0)

        auto dfsRes = topologicalSortDFS(V, adj);
        auto kahnRes = topologicalSortKahns(V, adj);
        cout << "Edges: V0->V1, V2->V3 (V4, V5 isolated)\n";
        cout << "DFS Topological Order : ";
        printOrderWithNames(dfsRes.order, names);
        cout << "Kahn's Order          : ";
        printOrderWithNames(kahnRes.order, names);

        bool ok = isValidTopologicalOrder(V, adj, dfsRes.order) &&
                  isValidTopologicalOrder(V, adj, kahnRes.order);
        cout << "Verification Status   : " << (ok ? "PASS" : "FAIL") << "\n";
    } else if (caseId == 3) {
        cout << "Description: Special Case - Cyclic Directed Graph (Mutual Prerequisite Deadlock)\n";
        vector<string> names = {"T0", "T1", "T2", "T3", "T4"};
        int V = 5;
        vector<vector<int>> adj(V);
        adj[0].push_back(1);
        adj[1].push_back(2);
        adj[2].push_back(3);
        adj[3].push_back(1); // Cycle: T1 -> T2 -> T3 -> T1
        adj[0].push_back(4);

        auto dfsRes = topologicalSortDFS(V, adj);
        auto kahnRes = topologicalSortKahns(V, adj);

        cout << "Edges: T0->T1, T1->T2, T2->T3, T3->T1 (Cycle!), T0->T4\n";
        cout << "DFS Detection   : " << (dfsRes.hasCycle ? "CYCLE DETECTED (Correctly Rejected)" : "ERROR") << "\n";
        cout << "Kahn's Detection: " << (kahnRes.hasCycle ? "CYCLE DETECTED (Correctly Rejected)" : "ERROR") << "\n";
        cout << "Verification Status: " << (dfsRes.hasCycle && kahnRes.hasCycle ? "PASS" : "FAIL") << "\n";
    } else {
        cout << "Description: Boundary Case - Single Vertex Graph (V=1, E=0)\n";
        vector<string> names = {"ROOT"};
        vector<vector<int>> adj(1);
        auto dfsRes = topologicalSortDFS(1, adj);
        auto kahnRes = topologicalSortKahns(1, adj);
        cout << "DFS Order   : "; printOrderWithNames(dfsRes.order, names);
        cout << "Kahn Order  : "; printOrderWithNames(kahnRes.order, names);
        bool ok = (dfsRes.order == vector<int>{0} && kahnRes.order == vector<int>{0});
        cout << "Verification: " << (ok ? "PASS" : "FAIL") << "\n";
    }
}

static void runBenchmarks() {
    mt19937 rng(42);
    vector<int> vertices = {1000, 2500, 5000, 10000, 20000, 40000};
    cout << "BENCH_HEADER,v,dfs_ms,kahn_ms,edges,valid\n";

    for (int V : vertices) {
        // Generate random sparse-to-medium DAG by only adding edges u -> v with u < v after shuffling vertex labels
        vector<int> perm(V);
        for (int i = 0; i < V; ++i) perm[i] = i;
        shuffle(perm.begin(), perm.end(), rng);

        vector<vector<int>> adj(V);
        long long E = 0;
        int avgOut = 6;
        uniform_int_distribution<int> stepDist(1, max(2, V / 20));
        for (int i = 0; i < V - 1; ++i) {
            for (int k = 0; k < avgOut; ++k) {
                int j = i + stepDist(rng);
                if (j < V) {
                    adj[perm[i]].push_back(perm[j]);
                    ++E;
                }
            }
        }

        const int reps = 5;
        double dfsMs = 0.0, kahnMs = 0.0;
        TopoResult dRes, kRes;
        for (int r = 0; r < reps; ++r) {
            auto t0 = chrono::steady_clock::now();
            dRes = topologicalSortDFS(V, adj);
            auto t1 = chrono::steady_clock::now();
            dfsMs += chrono::duration<double, milli>(t1 - t0).count();

            auto t2 = chrono::steady_clock::now();
            kRes = topologicalSortKahns(V, adj);
            auto t3 = chrono::steady_clock::now();
            kahnMs += chrono::duration<double, milli>(t3 - t2).count();
        }
        bool ok = !dRes.hasCycle && !kRes.hasCycle &&
                  isValidTopologicalOrder(V, adj, dRes.order) &&
                  isValidTopologicalOrder(V, adj, kRes.order);
        cout << fixed << setprecision(4)
             << "BENCH," << V << "," << (dfsMs / reps) << "," << (kahnMs / reps)
             << "," << E << "," << (ok ? 1 : 0) << "\n";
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
