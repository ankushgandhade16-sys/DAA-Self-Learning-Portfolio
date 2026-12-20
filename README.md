# Design and Analysis of Algorithms (26ECSC202) — Self-Learning & Lab Portfolio

**Student:** Ankush Gandhade  
**SRN:** `02FE25BCI036`  
**Semester & Division:** 3rd Semester, Division D  
**Program:** B.E. Computer Science and Engineering (AI)  
**Institution:** KLE Technological University (Dr. M. S. Sheshgiri Campus, Belagavi)  
**Academic Year:** 2026–27

---

## Repository Contents

This repository hosts the verified C++17 implementations, rendered test-case terminal outputs, and empirical benchmark charts for the **Design and Analysis of Algorithms** (`26ECSC202`) & **Algorithms Laboratory** self-learning topics.

| # | Topic | Paradigm / Comparison | C++17 Source | Terminal Outputs | Benchmark Graph |
|---|---|---|---|---|---|
| 02 | **Strassen's Matrix Multiplication** | Divide & Conquer vs Conventional $O(n^3)$ `ikj` | [`cpp/02_strassen.cpp`](cpp/02_strassen.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/02_strassen_benchmark.png) |
| 03 | **Generating Combinatorial Objects** | Johnson–Trotter, Lexicographic, Gray Code vs Recursive Backtracking | [`cpp/03_combinatorial.cpp`](cpp/03_combinatorial.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/03_combinatorial_benchmark.png) |
| 04 | **Topological Sorting (DFS-Based)** | 3-Color DFS Post-Order vs Kahn's Source-Removal BFS | [`cpp/04_topological_sort.cpp`](cpp/04_topological_sort.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/04_topological_sort_benchmark.png) |
| 05 | **Skip Lists** | Probabilistic Express Lanes ($p = 0.5$) vs Balanced AVL Tree | [`cpp/05_skip_list.cpp`](cpp/05_skip_list.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/05_skip_list_benchmark.png) |
| 06 | **Boyer–Moore Pattern Matching** | Bad-Character + Strong Good-Suffix vs Brute Force | [`cpp/06_boyer_moore.cpp`](cpp/06_boyer_moore.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/06_boyer_moore_benchmark.png) |
| 07 | **Traveling Salesperson Problem** | Least-Cost Branch & Bound (RCM) vs Exhaustive $O((n-1)!)$ | [`cpp/07_tsp_bnb.cpp`](cpp/07_tsp_bnb.cpp) | [4 Test Cases](output/screenshots/) | [Chart](output/graphs/07_tsp_bnb_benchmark.png) |

---

## Build & Run Instructions

Requires any C++17-compliant compiler (tested with `g++ 16.1.0` / `-O2 -std=c++17 -Wall -Wextra`).

```bash
# Example: Strassen's Matrix Multiplication
g++ -O2 -std=c++17 -Wall -Wextra cpp/02_strassen.cpp -o strassen
./strassen             # Run all 4 verification test cases (Normal, Boundary, Special)
./strassen --case 1    # Run a specific test case (1..4)
./strassen --bench     # Run empirical runtime & operation-count benchmarks
```

Replace `cpp/02_strassen.cpp` with any of the 6 files in `cpp/` (`03_combinatorial.cpp` through `07_tsp_bnb.cpp`) to compile and run its test suite and benchmarks.
