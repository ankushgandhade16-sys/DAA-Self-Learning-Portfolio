/**
 * 05_skip_list.cpp
 * Design and Analysis of Algorithms (26ECSC202) & Algorithms Laboratory
 * Student: Ankush Gandhade | SRN: 02FE25BCI036 | Sem III, Div D
 *
 * Topic 5: Skip Lists (Probabilistic Search Structure)
 * Implements insert, delete, search with express lanes (p = 0.5) and compares
 * empirical performance and search comparisons against a self-balancing AVL Tree.
 */

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace std;

// ===================== 1. PROBABILISTIC SKIP LIST =====================
class SkipList {
private:
    struct Node {
        int key;
        vector<Node*> forward;
        Node(int k, int lvl) : key(k), forward(lvl + 1, nullptr) {}
    };

    int maxLevel;
    double prob;
    int currentLevel;
    Node* head;
    size_t count;
    mt19937 rng;
    uniform_real_distribution<double> dist;

    int randomLevel() {
        int lvl = 0;
        while (dist(rng) < prob && lvl < maxLevel) {
            ++lvl;
        }
        return lvl;
    }

public:
    explicit SkipList(int maxLvl = 18, double p = 0.5, unsigned int seed = 2026)
        : maxLevel(maxLvl), prob(p), currentLevel(0), count(0), rng(seed), dist(0.0, 1.0) {
        head = new Node(numeric_limits<int>::min(), maxLevel);
    }

    ~SkipList() {
        Node* cur = head;
        while (cur) {
            Node* nxt = cur->forward[0];
            delete cur;
            cur = nxt;
        }
    }

    bool search(int key, long long* comparisons = nullptr) const {
        Node* cur = head;
        for (int i = currentLevel; i >= 0; --i) {
            while (cur->forward[i] && cur->forward[i]->key < key) {
                if (comparisons) ++(*comparisons);
                cur = cur->forward[i];
            }
        }
        cur = cur->forward[0];
        if (comparisons && cur) ++(*comparisons);
        return (cur != nullptr && cur->key == key);
    }

    bool insert(int key) {
        vector<Node*> update(maxLevel + 1, nullptr);
        Node* cur = head;
        for (int i = currentLevel; i >= 0; --i) {
            while (cur->forward[i] && cur->forward[i]->key < key) {
                cur = cur->forward[i];
            }
            update[i] = cur;
        }
        cur = cur->forward[0];
        if (cur && cur->key == key) return false; // Duplicate key ignored

        int newLvl = randomLevel();
        if (newLvl > currentLevel) {
            for (int i = currentLevel + 1; i <= newLvl; ++i) {
                update[i] = head;
            }
            currentLevel = newLvl;
        }

        Node* newNode = new Node(key, newLvl);
        for (int i = 0; i <= newLvl; ++i) {
            newNode->forward[i] = update[i]->forward[i];
            update[i]->forward[i] = newNode;
        }
        ++count;
        return true;
    }

    bool remove(int key) {
        vector<Node*> update(maxLevel + 1, nullptr);
        Node* cur = head;
        for (int i = currentLevel; i >= 0; --i) {
            while (cur->forward[i] && cur->forward[i]->key < key) {
                cur = cur->forward[i];
            }
            update[i] = cur;
        }
        cur = cur->forward[0];
        if (!cur || cur->key != key) return false;

        for (int i = 0; i <= currentLevel; ++i) {
            if (update[i]->forward[i] != cur) break;
            update[i]->forward[i] = cur->forward[i];
        }
        delete cur;
        while (currentLevel > 0 && head->forward[currentLevel] == nullptr) {
            --currentLevel;
        }
        --count;
        return true;
    }

    vector<int> inorderKeys() const {
        vector<int> keys;
        keys.reserve(count);
        Node* cur = head->forward[0];
        while (cur) {
            keys.push_back(cur->key);
            cur = cur->forward[0];
        }
        return keys;
    }

    int height() const { return currentLevel + 1; }
    size_t size() const { return count; }

    void display() const {
        cout << "SkipList (size=" << count << ", levels=" << (currentLevel + 1) << "):\n";
        for (int i = currentLevel; i >= 0; --i) {
            cout << "  L" << i << ": HEAD -> ";
            Node* cur = head->forward[i];
            while (cur) {
                cout << cur->key << " -> ";
                cur = cur->forward[i];
            }
            cout << "NULL\n";
        }
    }
};

// ===================== 2. ALTERNATIVE: AVL BALANCED SEARCH TREE =====================
class AVLTree {
private:
    struct Node {
        int key;
        int height;
        Node* left;
        Node* right;
        explicit Node(int k) : key(k), height(1), left(nullptr), right(nullptr) {}
    };

    Node* root = nullptr;
    size_t count = 0;

    static int h(Node* n) { return n ? n->height : 0; }
    static int balanceFactor(Node* n) { return n ? h(n->left) - h(n->right) : 0; }
    static void updateHeight(Node* n) { n->height = 1 + max(h(n->left), h(n->right)); }

    static Node* rotateRight(Node* y) {
        Node* x = y->left;
        Node* T2 = x->right;
        x->right = y;
        y->left = T2;
        updateHeight(y);
        updateHeight(x);
        return x;
    }

    static Node* rotateLeft(Node* x) {
        Node* y = x->right;
        Node* T2 = y->left;
        y->left = x;
        x->right = T2;
        updateHeight(x);
        updateHeight(y);
        return y;
    }

    static Node* rebalance(Node* node) {
        updateHeight(node);
        int bf = balanceFactor(node);
        if (bf > 1) {
            if (balanceFactor(node->left) < 0) node->left = rotateLeft(node->left);
            return rotateRight(node);
        }
        if (bf < -1) {
            if (balanceFactor(node->right) > 0) node->right = rotateRight(node->right);
            return rotateLeft(node);
        }
        return node;
    }

    Node* insertNode(Node* node, int key, bool& inserted) {
        if (!node) {
            inserted = true;
            return new Node(key);
        }
        if (key < node->key) node->left = insertNode(node->left, key, inserted);
        else if (key > node->key) node->right = insertNode(node->right, key, inserted);
        else return node;
        return rebalance(node);
    }

    static Node* minNode(Node* node) {
        while (node->left) node = node->left;
        return node;
    }

    Node* removeNode(Node* node, int key, bool& removed) {
        if (!node) return nullptr;
        if (key < node->key) node->left = removeNode(node->left, key, removed);
        else if (key > node->key) node->right = removeNode(node->right, key, removed);
        else {
            removed = true;
            if (!node->left || !node->right) {
                Node* child = node->left ? node->left : node->right;
                delete node;
                return child;
            }
            Node* succ = minNode(node->right);
            node->key = succ->key;
            bool dummy = false;
            node->right = removeNode(node->right, succ->key, dummy);
        }
        return rebalance(node);
    }

    static void destroy(Node* n) {
        if (!n) return;
        destroy(n->left);
        destroy(n->right);
        delete n;
    }

    static void inorderHelper(Node* n, vector<int>& out) {
        if (!n) return;
        inorderHelper(n->left, out);
        out.push_back(n->key);
        inorderHelper(n->right, out);
    }

public:
    ~AVLTree() { destroy(root); }

    bool insert(int key) {
        bool inserted = false;
        root = insertNode(root, key, inserted);
        if (inserted) ++count;
        return inserted;
    }

    bool remove(int key) {
        bool removed = false;
        root = removeNode(root, key, removed);
        if (removed) --count;
        return removed;
    }

    bool search(int key, long long* comparisons = nullptr) const {
        Node* cur = root;
        while (cur) {
            if (comparisons) ++(*comparisons);
            if (key == cur->key) return true;
            cur = (key < cur->key) ? cur->left : cur->right;
        }
        return false;
    }

    vector<int> inorderKeys() const {
        vector<int> out;
        out.reserve(count);
        inorderHelper(root, out);
        return out;
    }

    int height() const { return h(root); }
    size_t size() const { return count; }
};

static void runCase(int caseId) {
    cout << "=================================================================\n";
    cout << "SKIP LIST (vs AVL TREE) - TEST CASE " << caseId << "\n";
    cout << "=================================================================\n";

    if (caseId == 1) {
        cout << "Description: Normal Case - Insert {3, 6, 7, 9, 12, 19, 17, 26, 21, 25}, Search & Delete\n\n";
        SkipList sl(16, 0.5, 101);
        AVLTree avl;
        vector<int> keys = {3, 6, 7, 9, 12, 19, 17, 26, 21, 25};
        for (int k : keys) {
            sl.insert(k);
            avl.insert(k);
        }
        sl.display();

        long long c1 = 0, c2 = 0;
        bool f19 = sl.search(19, &c1);
        bool f15 = sl.search(15, &c2);
        cout << "\nSearch(19) -> " << (f19 ? "FOUND" : "NOT FOUND") << " (comparisons=" << c1 << ")\n";
        cout << "Search(15) -> " << (f15 ? "FOUND" : "NOT FOUND") << " (comparisons=" << c2 << ")\n";

        sl.remove(19); sl.remove(3);
        avl.remove(19); avl.remove(3);
        cout << "\nAfter Deleting 19 and 3:\n";
        sl.display();

        bool ok = (sl.inorderKeys() == avl.inorderKeys()) && f19 && !f15 && !sl.search(19);
        cout << "\nAVL Parity & Operations Check: " << (ok ? "PASS" : "FAIL") << "\n";
    } else if (caseId == 2) {
        cout << "Description: Boundary Cases - Empty Skip List, Single Element, Duplicate Insertion\n\n";
        SkipList sl(16, 0.5, 42);
        bool emptySearch = sl.search(10);
        bool emptyDelete = sl.remove(10);
        bool ins1 = sl.insert(42);
        bool insDup = sl.insert(42);
        bool found42 = sl.search(42);
        bool del42 = sl.remove(42);

        cout << "Search(10) on empty    : " << (emptySearch ? "FOUND" : "NOT FOUND") << "\n";
        cout << "Remove(10) on empty    : " << (emptyDelete ? "TRUE" : "FALSE") << "\n";
        cout << "Insert(42) first time  : " << (ins1 ? "INSERTED" : "IGNORED") << "\n";
        cout << "Insert(42) duplicate   : " << (insDup ? "INSERTED" : "IGNORED (Idempotent)") << "\n";
        cout << "Search(42) before del  : " << (found42 ? "FOUND" : "NOT FOUND") << "\n";
        cout << "Remove(42) & final size: " << (del42 ? "DELETED" : "FAIL") << " (size=" << sl.size() << ")\n";

        bool ok = (!emptySearch && !emptyDelete && ins1 && !insDup && found42 && del42 && sl.size() == 0);
        cout << "Verification Status    : " << (ok ? "PASS" : "FAIL") << "\n";
    } else if (caseId == 3) {
        cout << "Description: Special Case - Strictly Sorted Ascending Sequence (1..20)\n\n";
        SkipList sl(16, 0.5, 77);
        AVLTree avl;
        for (int i = 1; i <= 20; ++i) {
            sl.insert(i);
            avl.insert(i);
        }
        sl.display();
        long long slComp = 0, avlComp = 0;
        for (int i = 1; i <= 20; ++i) {
            sl.search(i, &slComp);
            avl.search(i, &avlComp);
        }
        cout << "\nHeight -> SkipList: " << sl.height() << " levels | AVL: " << avl.height() << " | Naive BST would be 20!\n";
        cout << "Total Search Comparisons (20 keys) -> SkipList: " << slComp << " | AVL: " << avlComp << "\n";
        bool ok = (sl.inorderKeys() == avl.inorderKeys() && sl.height() <= 10);
        cout << "Verification Status: " << (ok ? "PASS" : "FAIL") << "\n";
    } else {
        cout << "Description: Stress Consistency Check - 500 Random Insert/Delete Operations vs AVL\n\n";
        SkipList sl(16, 0.5, 999);
        AVLTree avl;
        mt19937 gen(123);
        uniform_int_distribution<int> keyDist(1, 200);
        for (int i = 0; i < 500; ++i) {
            int k = keyDist(gen);
            if (i % 3 == 0) {
                sl.remove(k);
                avl.remove(k);
            } else {
                sl.insert(k);
                avl.insert(k);
            }
        }
        bool ok = (sl.inorderKeys() == avl.inorderKeys());
        cout << "Final Element Count: SkipList=" << sl.size() << ", AVL=" << avl.size() << "\n";
        cout << "Verification Status: " << (ok ? "PASS (Exact Inorder Parity)" : "FAIL") << "\n";
    }
}

static void runBenchmarks() {
    vector<int> sizes = {1000, 5000, 10000, 25000, 50000, 100000};
    cout << "BENCH_HEADER,n,skiplist_ms,avl_ms,sl_avg_cmp,avl_avg_cmp\n";
    mt19937 rng(2026);

    for (int n : sizes) {
        vector<int> keys(n);
        for (int i = 0; i < n; ++i) keys[i] = i;
        shuffle(keys.begin(), keys.end(), rng);

        vector<int> queries(n);
        for (int i = 0; i < n; ++i) queries[i] = rng() % (n + n / 5);

        SkipList sl(20, 0.5, 2026);
        auto t0 = chrono::steady_clock::now();
        for (int k : keys) sl.insert(k);
        long long slCmp = 0;
        for (int q : queries) sl.search(q, &slCmp);
        for (int i = 0; i < n / 2; ++i) sl.remove(keys[i]);
        auto t1 = chrono::steady_clock::now();
        double slMs = chrono::duration<double, milli>(t1 - t0).count();

        AVLTree avl;
        auto t2 = chrono::steady_clock::now();
        for (int k : keys) avl.insert(k);
        long long avlCmp = 0;
        for (int q : queries) avl.search(q, &avlCmp);
        for (int i = 0; i < n / 2; ++i) avl.remove(keys[i]);
        auto t3 = chrono::steady_clock::now();
        double avlMs = chrono::duration<double, milli>(t3 - t2).count();

        if (sl.inorderKeys() != avl.inorderKeys()) {
            cerr << "Parity mismatch at n=" << n << "\n";
            exit(1);
        }

        cout << fixed << setprecision(4)
             << "BENCH," << n << "," << slMs << "," << avlMs << ","
             << (static_cast<double>(slCmp) / n) << "," << (static_cast<double>(avlCmp) / n) << "\n";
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
