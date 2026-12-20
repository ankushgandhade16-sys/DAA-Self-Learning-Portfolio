/**
 * 06_boyer_moore.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 6: Boyer-Moore Pattern Matching (Space-Time Tradeoff)
 * Implements full Boyer-Moore with Bad-Character Heuristic + Strong Good-Suffix
 * Heuristic, and compares running time and character comparisons against Brute-Force.
 */

#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace std;

struct MatchResult {
    vector<int> positions;
    long long comparisons = 0;
};

// Alternative: Brute-Force Pattern Matching O(n * m)
static MatchResult bruteForceSearch(const string& text, const string& pattern) {
    MatchResult res;
    int n = static_cast<int>(text.size());
    int m = static_cast<int>(pattern.size());
    if (m == 0) {
        res.positions.push_back(0);
        return res;
    }
    if (m > n) return res;

    for (int i = 0; i <= n - m; ++i) {
        int j = 0;
        while (j < m) {
            ++res.comparisons;
            if (text[i + j] != pattern[j]) break;
            ++j;
        }
        if (j == m) res.positions.push_back(i);
    }
    return res;
}

// Bad-Character Table: last occurrence of each ASCII char in pattern[0..m-1]
static array<int, 256> buildBadCharTable(const string& pattern) {
    array<int, 256> badChar;
    badChar.fill(-1);
    for (int i = 0; i < static_cast<int>(pattern.size()); ++i) {
        badChar[static_cast<unsigned char>(pattern[i])] = i;
    }
    return badChar;
}

// Strong Good-Suffix Preprocessing O(m)
static vector<int> buildGoodSuffixTable(const string& pattern) {
    int m = static_cast<int>(pattern.size());
    vector<int> shift(m + 1, 0);
    vector<int> bpos(m + 1, 0);

    int i = m;
    int j = m + 1;
    bpos[i] = j;

    // Case 1: Matching suffix occurs elsewhere inside pattern
    while (i > 0) {
        while (j <= m && pattern[i - 1] != pattern[j - 1]) {
            if (shift[j] == 0) shift[j] = j - i;
            j = bpos[j];
        }
        --i;
        --j;
        bpos[i] = j;
    }

    // Case 2: Prefix of pattern matches a suffix of the good suffix
    j = bpos[0];
    for (i = 0; i <= m; ++i) {
        if (shift[i] == 0) shift[i] = j;
        if (i == j) j = bpos[j];
    }
    return shift;
}

// Primary: Full Boyer-Moore Pattern Matching (Bad-Character + Good-Suffix)
static MatchResult boyerMooreSearch(const string& text, const string& pattern) {
    MatchResult res;
    int n = static_cast<int>(text.size());
    int m = static_cast<int>(pattern.size());
    if (m == 0) {
        res.positions.push_back(0);
        return res;
    }
    if (m > n) return res;

    array<int, 256> badChar = buildBadCharTable(pattern);
    vector<int> goodSuffix = buildGoodSuffixTable(pattern);

    int s = 0;
    while (s <= n - m) {
        int j = m - 1;
        while (j >= 0) {
            ++res.comparisons;
            if (pattern[j] != text[s + j]) break;
            --j;
        }
        if (j < 0) {
            res.positions.push_back(s);
            s += goodSuffix[0];
        } else {
            int bcShift = max(1, j - badChar[static_cast<unsigned char>(text[s + j])]);
            int gsShift = goodSuffix[j + 1];
            s += max(bcShift, gsShift);
        }
    }
    return res;
}

static void printPositions(const vector<int>& pos) {
    cout << "[";
    for (size_t i = 0; i < pos.size(); ++i) {
        cout << pos[i] << (i + 1 < pos.size() ? ", " : "");
    }
    cout << "]";
}

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "BOYER-MOORE PATTERN MATCHING - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    string desc, text, pattern;
    if (caseId == 1) {
        desc = "Normal Case: Multiple Pattern Occurrences in Text";
        text = "BIGDATAANALYSIS_FOR_DATA_SCIENCE_AND_DATA_MINING";
        pattern = "DATA";
    } else if (caseId == 2) {
        desc = "Boundary Case: Pattern Longer Than Text & Single-Character Match";
        text = "ALG";
        pattern = "ALGORITHMS";
    } else if (caseId == 3) {
        desc = "Special Case: Sublinear Jump Advantage via Bad-Character Heuristic";
        text = "FIND_IN_A_HAYSTACK_WITHOUT_MATCHING_UNTIL_ALGORITHM_APPEARS_HERE";
        pattern = "ALGORITHM";
    } else {
        desc = "Special Case: Overlapping Periodic Pattern Matches";
        text = "ABABABABABCABABAB";
        pattern = "ABAB";
    }

    cout << "Description : " << desc << "\n";
    cout << "Text (n=" << text.size() << ")   : \"" << text << "\"\n";
    cout << "Pattern (m=" << pattern.size() << "): \"" << pattern << "\"\n\n";

    if (!pattern.empty()) {
        auto bc = buildBadCharTable(pattern);
        auto gs = buildGoodSuffixTable(pattern);
        cout << "Bad-Character Last Index (in pattern): ";
        vector<bool> seen(256, false);
        for (char c : pattern) {
            unsigned char uc = static_cast<unsigned char>(c);
            if (!seen[uc]) {
                seen[uc] = true;
                cout << "'" << c << "'=" << bc[uc] << "  ";
            }
        }
        cout << "\nGood-Suffix Shift Table gs[0..m]     : [";
        for (size_t i = 0; i < gs.size(); ++i) {
            cout << gs[i] << (i + 1 < gs.size() ? ", " : "");
        }
        cout << "]\n\n";
    }

    MatchResult bf = bruteForceSearch(text, pattern);
    MatchResult bm = boyerMooreSearch(text, pattern);

    cout << "Expected Matches (Brute Force): "; printPositions(bf.positions);
    cout << " | Comparisons = " << bf.comparisons << "\n";
    cout << "Actual Matches   (Boyer-Moore): "; printPositions(bm.positions);
    cout << " | Comparisons = " << bm.comparisons << "\n";

    double ratio = bm.comparisons > 0 ? static_cast<double>(bf.comparisons) / bm.comparisons : 1.0;
    cout << fixed << setprecision(2)
         << "Comparison Reduction Factor   : " << ratio << "x fewer comparisons\n";
    cout << "Verification Status           : " << (bf.positions == bm.positions ? "PASS" : "FAIL") << "\n";
}

static void runBenchmarks() {
    mt19937 rng(2026);
    const string alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ_0123456789 ";
    uniform_int_distribution<size_t> charDist(0, alphabet.size() - 1);

    vector<int> textSizes = {50000, 100000, 250000, 500000, 1000000, 2000000};
    const string pattern = "KLE_ALGO_PATTERN"; // length m = 16

    cout << "BENCH_HEADER,n,boyer_moore_ms,brute_force_ms,bm_comparisons,bf_comparisons\n";
    for (int n : textSizes) {
        string text(n, ' ');
        for (int i = 0; i < n; ++i) text[i] = alphabet[charDist(rng)];
        // Inject 8 real occurrences across the text
        for (int k = 1; k <= 8; ++k) {
            int pos = (n / 9) * k;
            if (pos + static_cast<int>(pattern.size()) < n) {
                text.replace(pos, pattern.size(), pattern);
            }
        }

        const int reps = (n <= 250000) ? 5 : 3;
        double bmMs = 0.0, bfMs = 0.0;
        MatchResult bmRes, bfRes;

        for (int r = 0; r < reps; ++r) {
            auto t0 = chrono::steady_clock::now();
            bmRes = boyerMooreSearch(text, pattern);
            auto t1 = chrono::steady_clock::now();
            bmMs += chrono::duration<double, milli>(t1 - t0).count();

            auto t2 = chrono::steady_clock::now();
            bfRes = bruteForceSearch(text, pattern);
            auto t3 = chrono::steady_clock::now();
            bfMs += chrono::duration<double, milli>(t3 - t2).count();
        }
        if (bmRes.positions != bfRes.positions) {
            cerr << "Mismatch at n=" << n << "\n";
            exit(1);
        }

        cout << fixed << setprecision(4)
             << "BENCH," << n << "," << (bmMs / reps) << "," << (bfMs / reps)
             << "," << bmRes.comparisons << "," << bfRes.comparisons << "\n";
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
