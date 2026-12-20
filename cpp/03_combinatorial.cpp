/**
 * 03_combinatorial.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 3: Generating Combinatorial Objects
 * Implements systematic generation of:
 *   1. Permutations: Johnson-Trotter (Minimal-Change) & Lexicographic Next-Permutation vs Recursive Swap Backtracking
 *   2. Combinations C(n, r): Lexicographic Iterative Generator vs Recursive Include/Exclude
 *   3. Subsets (Power Set 2^n): Binary Reflected Gray Code vs Bitmask Enumeration
 */

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace std;

// 1A. Johnson-Trotter Minimal-Change Permutation Generator (O(n!))
static vector<vector<int>> generatePermutationsJT(int n) {
    if (n <= 0) return {{}};
    vector<vector<int>> result;
    vector<int> a(n);
    vector<int> dir(n, -1); // -1 = LEFT, +1 = RIGHT
    for (int i = 0; i < n; ++i) a[i] = i + 1;

    result.push_back(a);
    while (true) {
        int mobileIdx = -1;
        int mobileVal = -1;
        for (int i = 0; i < n; ++i) {
            int nxt = i + dir[i];
            if (nxt >= 0 && nxt < n && a[i] > a[nxt]) {
                if (a[i] > mobileVal) {
                    mobileVal = a[i];
                    mobileIdx = i;
                }
            }
        }
        if (mobileIdx == -1) break;

        int swapIdx = mobileIdx + dir[mobileIdx];
        swap(a[mobileIdx], a[swapIdx]);
        swap(dir[mobileIdx], dir[swapIdx]);
        for (int i = 0; i < n; ++i) {
            if (a[i] > mobileVal) dir[i] = -dir[i];
        }
        result.push_back(a);
    }
    return result;
}

// 1B. Lexicographic Unique Permutations (handles duplicates cleanly)
static vector<vector<int>> generateLexPermutations(vector<int> elems) {
    sort(elems.begin(), elems.end());
    vector<vector<int>> result;
    do {
        result.push_back(elems);
    } while (next_permutation(elems.begin(), elems.end()));
    return result;
}

// 1C. Alternative: Recursive Swap Backtracking Permutations
static void permBacktrackHelper(vector<int>& a, int l, vector<vector<int>>& out) {
    if (l == static_cast<int>(a.size())) {
        out.push_back(a);
        return;
    }
    for (int i = l; i < static_cast<int>(a.size()); ++i) {
        swap(a[l], a[i]);
        permBacktrackHelper(a, l + 1, out);
        swap(a[l], a[i]);
    }
}

static long long countPermsBacktrack(vector<int>& a, int l) {
    if (l == static_cast<int>(a.size())) return 1;
    long long cnt = 0;
    for (int i = l; i < static_cast<int>(a.size()); ++i) {
        swap(a[l], a[i]);
        cnt += countPermsBacktrack(a, l + 1);
        swap(a[l], a[i]);
    }
    return cnt;
}

// 2. Combinations C(n, r) via Iterative Lexicographic Algorithm
static vector<vector<int>> generateCombinations(const vector<int>& pool, int r) {
    int n = static_cast<int>(pool.size());
    vector<vector<int>> result;
    if (r < 0 || r > n) return result;
    if (r == 0) {
        result.push_back({});
        return result;
    }
    vector<int> idx(r);
    for (int i = 0; i < r; ++i) idx[i] = i;

    while (true) {
        vector<int> comb(r);
        for (int i = 0; i < r; ++i) comb[i] = pool[idx[i]];
        result.push_back(comb);

        int i = r - 1;
        while (i >= 0 && idx[i] == n - r + i) --i;
        if (i < 0) break;
        ++idx[i];
        for (int j = i + 1; j < r; ++j) idx[j] = idx[j - 1] + 1;
    }
    return result;
}

// 3A. Subsets via Binary Reflected Gray Code (BRGC)
static vector<vector<int>> generateSubsetsGrayCode(const vector<int>& pool) {
    int n = static_cast<int>(pool.size());
    vector<vector<int>> result;
    unsigned long long total = 1ULL << n;
    result.reserve(static_cast<size_t>(total));
    for (unsigned long long i = 0; i < total; ++i) {
        unsigned long long gray = i ^ (i >> 1);
        vector<int> sub;
        for (int b = 0; b < n; ++b) {
            if ((gray >> b) & 1ULL) sub.push_back(pool[b]);
        }
        result.push_back(sub);
    }
    return result;
}

// 3B. Alternative: Recursive Include/Exclude Subsets counter for benchmarking
static unsigned long long countSubsetsRecursive(int idx, int n, unsigned long long mask) {
    if (idx == n) return mask;
    return countSubsetsRecursive(idx + 1, n, mask) ^
           countSubsetsRecursive(idx + 1, n, mask | (1ULL << idx));
}

static void printVec(const vector<int>& v) {
    cout << "{";
    for (size_t i = 0; i < v.size(); ++i) {
        cout << v[i] << (i + 1 < v.size() ? ", " : "");
    }
    cout << "}";
}

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "GENERATING COMBINATORIAL OBJECTS - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    if (caseId == 1) {
        cout << "Description: Normal Case - Permutations (n=3), Combinations C(4,2), Gray Subsets (n=3)\n\n";
        auto perms = generatePermutationsJT(3);
        cout << "[1] Johnson-Trotter Permutations of {1, 2, 3} (Total = " << perms.size() << "):\n  ";
        for (size_t i = 0; i < perms.size(); ++i) {
            printVec(perms[i]);
            cout << (i + 1 < perms.size() ? " -> " : "\n");
        }

        auto combs = generateCombinations({10, 20, 30, 40}, 2);
        cout << "\n[2] Combinations C(4, 2) of {10, 20, 30, 40} (Total = " << combs.size() << "):\n  ";
        for (size_t i = 0; i < combs.size(); ++i) {
            printVec(combs[i]);
            cout << (i + 1 < combs.size() ? ", " : "\n");
        }

        auto subs = generateSubsetsGrayCode({1, 2, 3});
        cout << "\n[3] Power Set via Binary Reflected Gray Code of {1, 2, 3} (Total = " << subs.size() << "):\n  ";
        for (size_t i = 0; i < subs.size(); ++i) {
            printVec(subs[i]);
            cout << (i + 1 < subs.size() ? " | " : "\n");
        }
        bool ok = (perms.size() == 6 && combs.size() == 6 && subs.size() == 8);
        cout << "\nExpected Counts: 3!=6, C(4,2)=6, 2^3=8 | Actual: "
             << perms.size() << ", " << combs.size() << ", " << subs.size()
             << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    } else if (caseId == 2) {
        cout << "Description: Boundary Cases - Empty Set (n=0), r=0, r=n, and Invalid r>n\n\n";
        auto p1 = generatePermutationsJT(1);
        auto c0 = generateCombinations({5, 6, 7}, 0);
        auto cn = generateCombinations({5, 6, 7}, 3);
        auto cinv = generateCombinations({5, 6, 7}, 5);
        auto s0 = generateSubsetsGrayCode({});

        cout << "Permutations(n=1)      : "; printVec(p1[0]); cout << " (count=" << p1.size() << ")\n";
        cout << "Combinations C(3, 0)   : "; printVec(c0[0]); cout << " (count=" << c0.size() << ")\n";
        cout << "Combinations C(3, 3)   : "; printVec(cn[0]); cout << " (count=" << cn.size() << ")\n";
        cout << "Combinations C(3, 5)   : (count=" << cinv.size() << ", empty expected)\n";
        cout << "Subsets of {} (n=0)    : "; printVec(s0[0]); cout << " (count=" << s0.size() << ")\n";

        bool ok = (p1.size() == 1 && c0.size() == 1 && cn.size() == 1 && cinv.empty() && s0.size() == 1);
        cout << "\nVerification Status    : " << (ok ? "PASS (All Boundary Checks)" : "FAIL") << "\n";
    } else if (caseId == 3) {
        cout << "Description: Special Case - Multiset Unique Permutations vs Raw Swap Backtracking\n\n";
        vector<int> multi = {1, 1, 2, 2};
        auto uniqueLex = generateLexPermutations(multi);
        vector<vector<int>> rawBack;
        vector<int> copyVec = multi;
        permBacktrackHelper(copyVec, 0, rawBack);

        cout << "Input Multiset : {1, 1, 2, 2}\n";
        cout << "Unique Lexicographic Permutations (4! / (2!*2!) = 6):\n";
        for (size_t i = 0; i < uniqueLex.size(); ++i) {
            cout << "  " << (i + 1) << ". ";
            printVec(uniqueLex[i]);
            cout << "\n";
        }
        cout << "Raw Backtracking Count (with duplicates): " << rawBack.size() << "\n";
        cout << "Unique Lexicographic Count              : " << uniqueLex.size() << "\n";
        bool ok = (uniqueLex.size() == 6 && rawBack.size() == 24);
        cout << "Verification Status                     : " << (ok ? "PASS" : "FAIL") << "\n";
    } else {
        cout << "Description: Verification of Gray Code Minimal-Change Property (n=4, 16 subsets)\n\n";
        auto subs = generateSubsetsGrayCode({1, 2, 3, 4});
        int transitions = 0;
        for (size_t i = 0; i + 1 < subs.size(); ++i) {
            int maskA = 0, maskB = 0;
            for (int x : subs[i]) maskA |= (1 << (x - 1));
            for (int x : subs[i + 1]) maskB |= (1 << (x - 1));
            int diff = maskA ^ maskB;
            if ((diff & (diff - 1)) == 0) ++transitions;
        }
        cout << "Generated " << subs.size() << " subsets; single-element transitions verified: "
             << transitions << "/" << (subs.size() - 1) << "\n";
        cout << "Verification Status: " << (transitions == 15 ? "PASS" : "FAIL") << "\n";
    }
}

static void runBenchmarks() {
    cout << "BENCH_HEADER,n,lex_perm_ms,backtrack_perm_ms,gray_subset_ms,rec_subset_ms\n";
    // Compare Iterative Lexicographic/Gray vs Recursive Backtracking on permutations (n=5..10)
    // and subsets (n=12..22 mapped in same rows or paired cleanly)
    for (int n = 5; n <= 10; ++n) {
        vector<int> a(n);
        for (int i = 0; i < n; ++i) a[i] = i + 1;

        auto t0 = chrono::steady_clock::now();
        long long lexCnt = 0;
        vector<int> p = a;
        do { ++lexCnt; } while (next_permutation(p.begin(), p.end()));
        auto t1 = chrono::steady_clock::now();
        double lexMs = chrono::duration<double, milli>(t1 - t0).count();

        auto t2 = chrono::steady_clock::now();
        vector<int> b = a;
        long long recCnt = countPermsBacktrack(b, 0);
        auto t3 = chrono::steady_clock::now();
        double backMs = chrono::duration<double, milli>(t3 - t2).count();

        if (lexCnt != recCnt) exit(1);

        int subN = n + 12; // 17..22
        unsigned long long totalSub = 1ULL << subN;
        unsigned long long sinkGray = 0;
        auto t4 = chrono::steady_clock::now();
        for (unsigned long long i = 0; i < totalSub; ++i) {
            sinkGray ^= (i ^ (i >> 1));
        }
        auto t5 = chrono::steady_clock::now();
        double grayMs = chrono::duration<double, milli>(t5 - t4).count();

        auto t6 = chrono::steady_clock::now();
        unsigned long long sinkRec = countSubsetsRecursive(0, subN, 0ULL);
        auto t7 = chrono::steady_clock::now();
        double recSubMs = chrono::duration<double, milli>(t7 - t6).count();

        if (sinkGray != sinkRec) {
            cerr << "Parity mismatch\n";
            exit(1);
        }

        cout << fixed << setprecision(4)
             << "BENCH," << n << "," << lexMs << "," << backMs << "," << grayMs << "," << recSubMs << "\n";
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
