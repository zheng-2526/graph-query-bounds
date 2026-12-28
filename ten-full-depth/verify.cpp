// Full augmented boundaries for the ten prescribed graph values.
// C++20, assertions required. All graph data use 01,02,...,09,12,...,89 (LSB first).
// groups.txt rows: Wu and Peng, groups10.tsv, commit d22958328ec56c3da42f41dd6bb31a024d822a59.
// Keep LICENSE-Wu-Peng.txt with the data. This file does not import other verifiers.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using M = uint64_t;
using U = unsigned;
using P = array<int, 10>;
using Gr = set<P>;
constexpr M allE = (M(1) << 45) - 1;
constexpr U allV = (1U << 10) - 1;
constexpr P id = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
M E[10][10];
map<int, vector<P>> cat;
M table21[22];
const vector<int> core = {1, 4, 10, 14, 15, 16, 18, 19, 20, 21};
template <class F> M edges(F pred) {
    M g = 0;
    for (int i = 0; i < 10; i++)
        for (int j = i + 1; j < 10; j++)
            if (pred(i, j))
                g |= E[i][j];
    return g;
}
M T(int k) {
    return edges([k](int i, int j) { return i < k && j >= k; });
}
M Ugraph(int k) { return allE ^ T(k); }
M circ(set<int> D) {
    return edges([&](int i, int j) { return D.count(min(j - i, 10 - j + i)); });
}
M W() { return circ({2, 4, 5}); }
M sigma() { return (T(1) ^ E[0][9]) | E[8][9]; }
P perm(string s) {
    P p;
    assert(s.size() == 10);
    for (int i : id)
        p[i] = s[i] - '0';
    auto q = p;
    sort(q.begin(), q.end());
    assert(q == id);
    return p;
}
string str(P p) {
    string s;
    for (int x : p)
        s += char('0' + x);
    return s;
}
M image(M g, P p) {
    M h = 0;
    for (int i = 0; i < 10; i++)
        for (int j = i + 1; j < 10; j++)
            if (E[i][j] & g)
                h |= E[p[i]][p[j]];
    return h;
}
void input() {
    int k = 0;
    for (int i : id)
        for (int j = i + 1; j < 10; j++)
            E[i][j] = E[j][i] = M(1) << k++;
    assert(k == 45 && E[0][1] == 1 && E[8][9] == M(1) << 44);
    ifstream f("truth21.tsv");
    string line;
    assert(getline(f, line) && line.find("value") == 0);
    for (int i = 1; i <= 21; i++) {
        int b, m;
        M g;
        string trip;
        assert(f >> b >> hex >> g >> dec >> m >> trip);
        assert(b == (i <= 7) && g <= allE && popcount(g) == m && trip.size() == 3);
        P p = id;
        for (int j = 0; j < 3; j++)
            p.at(trip[j] - '0') = trip[(j + 1) % 3] - '0';
        assert(p != id && perm(str(p)) == p && image(g, p) == g);
        table21[i] = g;
    }
    assert(!(f >> line));
    ifstream g("groups.txt");
    while (getline(g, line)) {
        istringstream is(line);
        int n;
        string s;
        assert(is >> n);
        while (is >> s)
            cat[n].push_back(perm(s));
    }
    assert(cat.at(36).size() == 1 && cat.at(425).size() == 4);
    assert(cat.size() == 2);
}
P mul(P a, P b) {
    for (int &x : b)
        x = a[x];
    return b;
}
P inv(P a) {
    P b;
    for (int i : id)
        b[a[i]] = i;
    return b;
}
Gr generated(vector<P> gens) {
    Gr g = {id};
    vector<P> queue = {id};
    for (size_t i = 0; i < queue.size(); i++)
        for (P p : gens) {
            auto r = mul(queue[i], p);
            if (g.insert(r).second)
                queue.push_back(r);
        }
    return g;
}
void structure(const Gr &h, const Gr &n, size_t order, size_t normal, P lift) {
    assert(h.size() == order && n.size() == normal && n.count(id) && h.count(lift));
    for (P x : h) {
        assert(perm(str(x)) == x);
        for (P y : h)
            assert(h.count(mul(x, y)));
        for (P y : n)
            assert(h.count(y) && n.count(mul(mul(x, y), inv(x))));
    }
    for (P x : n)
        for (P y : n)
            assert(n.count(mul(x, y)));
    P t = id;
    Gr join;
    for (size_t k = 0; k < order / normal; k++) {
        for (auto x : n)
            assert(join.insert(mul(t, x)).second);
        t = mul(t, lift);
    }
    assert(join == h && n.count(t));
}
vector<M> orbs(const Gr &h, M mark = 0) {
    vector<M> a;
    M seen = 0;
    for (int u : id)
        for (int v = u + 1; v < 10; v++)
            if (!(seen & E[u][v])) {
                M s = 0;
                for (P x : h)
                    s |= E[x[u]][x[v]];
                assert((s & E[u][v]) && !(s & seen));
                seen |= s;
                if (s == mark)
                    continue;
                assert(!(s & mark));
                a.push_back(s);
            }
    assert(seen == allE);
    return a;
}
vector<M> cube(vector<M> a, M start = 0) {
    assert(a.size() <= 16);
    vector<M> out(1U << a.size());
    for (U i = 0; i < out.size(); i++) {
        M g = start;
        for (U t = i; t; t &= t - 1)
            g |= a[countr_zero(t)];
        out[i] = g;
    }
    return out;
}
// Exact canonical label by ordered equitable refinement and individualization.
// A stable cell may stay unsplit precisely when all its transpositions preserve g.
struct Graph {
    M g;
    array<U, 10> adj = {};
    P deg = {}, ds = {};
    explicit Graph(M g) : g(g) {
        for (int u : id)
            for (int v : id)
                if (E[u][v] & g)
                    adj[u] |= 1U << v;
        for (int u : id)
            deg[u] = popcount(adj[u]);
        ds = deg;
        sort(ds.begin(), ds.end());
    }
    M canonical(vector<U> cells) const {
        for (;;) {
            vector<U> split;
            for (U c : cells) {
                if (has_single_bit(c)) {
                    split.push_back(c);
                    continue;
                }
                map<M, U> bins;
                for (U z = c; z; z &= z - 1) {
                    int v = countr_zero(z);
                    M key = 0;
                    for (U d : cells)
                        key = (key << 4) | popcount(adj[v] & d);
                    bins[key] |= 1U << v;
                }
                for (auto [unused, d] : bins)
                    split.push_back(d);
            }
            if (cells.size() == split.size())
                break;
            cells = move(split);
        }
        int i = -1;
        for (U k = 0; k < cells.size() && i < 0; k++) {
            U c = cells[k];
            int u = countr_zero(c);
            for (U z = c & (c - 1); z; z &= z - 1) {
                int v = countr_zero(z);
                if ((adj[u] ^ adj[v]) & ~((1U << u) | (1U << v)))
                    i = int(k);
            }
        }
        if (i < 0) {
            P p;
            int j = 0;
            for (U c : cells)
                for (; c; c &= c - 1)
                    p[countr_zero(c)] = j++;
            assert(j == 10);
            return image(g, p);
        }
        M ans = allE;
        for (U z = cells[i]; z; z &= z - 1) {
            U b = z & -z;
            auto fix = cells;
            fix[i] ^= b;
            fix.insert(fix.begin() + i, b);
            ans = min(ans, canonical(move(fix)));
        }
        return ans;
    }
};
map<M, M> labels;
M canon(M g) {
    auto [it, ins] = labels.emplace(g, 0);
    if (ins)
        it->second = Graph(g).canonical({allV});
    return it->second;
}
vector<M> kinds(vector<M> a) {
    for (auto &g : a)
        g = canon(g);
    return a;
}
// Non-induced spanning subgraph embedding. A source vertex must be able to
// inject its neighbors into the host's neighbors respecting degrees. The DFS
// then tries all injective maps on a connectivity/degree first ordering.
bool embed(M g, M h, P *witness = nullptr) {
    if (popcount(g) > popcount(h))
        return false;
    Graph s(g), t(h);
    for (int i : id)
        if (s.ds[i] > t.ds[i])
            return false;
    P order, im;
    array<U, 10> legal = {};
    for (int u : id) {
        for (int v : id)
            if (s.deg[u] <= t.deg[v]) {
                bool ok = true;
                for (int d = 2; d <= 9 && ok; d++) {
                    int a = 0, b = 0;
                    for (int w : id) {
                        a += ((s.adj[u] >> w) & 1U) && (s.deg[w] >= d);
                        b += ((t.adj[v] >> w) & 1U) && (t.deg[w] >= d);
                    }
                    ok = a <= b;
                }
                if (ok)
                    legal[u] |= 1U << v;
            }
        if (!legal[u])
            return false;
    }
    U used = 0;
    for (int i : id) {
        int best = -1;
        int at = -1;
        for (int u : id)
            if (!(used >> u & 1U)) {
                int score =
                    1000 * popcount(used & s.adj[u]) + 20 * s.deg[u] + 10 - popcount(legal[u]);
                if (score > best) {
                    best = score;
                    at = u;
                }
            }
        order[i] = at;
        used |= 1U << at;
    }
    auto dfs = [&](auto &&self, int i, U free) -> bool {
        if (i == 10)
            return true;
        int u = order[i];
        U z = legal[u] & free;
        for (int j = 0; j < i; j++)
            if (s.adj[u] >> order[j] & 1U)
                z &= t.adj[im[order[j]]];
        for (; z; z &= z - 1) {
            im[u] = countr_zero(z);
            if (self(self, i + 1, free ^ (1U << im[u])))
                return true;
        }
        return false;
    };
    if (!dfs(dfs, 0, allV))
        return false;
    assert(perm(str(im)) == im && !(image(g, im) & ~h));
    if (witness)
        *witness = im;
    return true;
}
map<pair<M, M>, bool> tests;
bool le(M g, M h) {
    if (popcount(g) > popcount(h))
        return false;
    auto [it, ins] = tests.emplace(make_pair(g, h), false);
    if (ins)
        it->second = embed(g, h);
    return it->second;
}
struct Pins {
    set<M> yes, no;
    void add(M g, bool value) { (value ? yes : no).insert(g); }
    bool below(M g) const {
        for (M y : yes)
            if (le(g, y))
                return true;
        return false;
    }
    bool above(M g) const {
        for (M n : no)
            if (le(n, g))
                return true;
        return false;
    }
    void check() const {
        for (M y : yes)
            assert(!above(y));
    }
};
Pins pins(bool bg = false) {
    Pins p;
    for (int i : core)
        p.add(table21[i], i <= 7);
    if (bg) {
        for (M g : {W(), Ugraph(1), Ugraph(2), Ugraph(3)})
            p.add(g, true);
        for (M g : {T(1), sigma()})
            p.add(g, false);
    }
    p.check();
    return p;
}

// Strict subgraph containment increases the original edge count. Branch in
// increasing edge count, and accept only after all strict lower types were accepted.
struct Domain {
    set<M> pos, neg;
    vector<M> free;
    map<M, int> loc; // 0,1,... free type, -1 forced yes, -2 forced no
    vector<M> need;
    Domain(vector<M> tags, const Pins &p) {
        p.check();
        for (M g : set<M>(tags.begin(), tags.end())) {
            bool a = p.below(g), b = p.above(g);
            assert(!(a && b));
            if (a) {
                pos.insert(g);
                loc[g] = -1;
            } else if (b) {
                neg.insert(g);
                loc[g] = -2;
            } else
                free.push_back(g);
        }
        sort(free.begin(), free.end(),
             [](M g, M h) { return pair{popcount(g), g} < pair{popcount(h), h}; });
        assert(free.size() <= 64);
        for (U i = 0; i < free.size(); i++) {
            loc[free[i]] = int(i);
            M z = 0;
            for (U j = 0; j < i; j++)
                if (le(free[j], free[i])) {
                    assert(popcount(free[j]) < popcount(free[i]));
                    z |= M(1) << j;
                }
            need.push_back(z);
        }
    }
    bool chosen(M g, M m) const {
        int j = loc.at(g);
        return j == -1 || (j >= 0 && (m >> j & 1));
    }
    vector<vector<U>> bytype(const vector<M> &tags) const {
        vector<vector<U>> lists(free.size() + 1);
        for (U s = 0; s < tags.size(); s++) {
            int k = loc.at(tags[s]);
            if (k != -2)
                lists.at(k + 1).push_back(s);
        }
        return lists;
    }
    template <class F, class A, class R> void walk(F fn, A accept, R restore) const {
        auto dfs = [&](auto &&self, U i, M z) -> void {
            if (i == free.size()) {
                fn(z);
                return;
            }
            self(self, i + 1, z);
            if (!(need[i] & ~z)) {
                auto undo = accept(i);
                self(self, i + 1, z | (M(1) << i));
                restore(undo);
            }
        };
        dfs(dfs, 0, 0);
    }
    template <class F> void visit(F fn) const {
        walk(fn, [](U) { return 0; }, [](int) {});
    }
    void count() const {
        cout << " types=" << loc.size() << " yes=" << pos.size() << " no=" << neg.size()
             << " free=" << free.size();
    }
};
int signof(U s) { return (popcount(s) & 1) ? -1 : 1; }
// Direct rank of the full augmented boundary matrix. Fixed and variable faces
// use the same rules; no cone quotient, matching or simplicial collapse.
// Previously inserted columns never change. On undo we discard only new pivots.
// The row coordinates include possible faces that are absent in some leaves,
// but any such row is zero in every currently inserted column.
struct Chains {
    int p, n = 0, euler = 0;
    vector<int> row;
    vector<U> active, pivots;
    vector<unsigned char> live;
    vector<vector<M>> basis2;
    vector<vector<int>> basis5;
    array<int, 18> cells = {};
    Chains(int field, U ambient, const vector<vector<U>> &lists)
        : p(field), row(ambient, -1), live(ambient) {
        assert(p == 2 || p == 5);
        for (const auto &list : lists)
            for (U s : list)
                row.at(s) = 1;
        for (auto &r : row)
            if (r >= 0)
                r = n++;
        if (p == 2)
            basis2.resize(n);
        else
            basis5.resize(n);
    }
    using Token = pair<size_t, size_t>;
    Token snapshot() const { return {active.size(), pivots.size()}; }
    void rollback(Token t) {
        while (active.size() > t.first) {
            U s = active.back();
            active.pop_back();
            assert(live[s]);
            live[s] = 0;
            cells[popcount(s)]--;
            euler -= signof(s);
        }
        while (pivots.size() > t.second) {
            U r = pivots.back();
            pivots.pop_back();
            if (p == 2)
                basis2.at(r).clear();
            else
                basis5.at(r).clear();
        }
        // Degrees of the current pivots are recorded on a parallel stack.
        while (pivDegrees.size() > pivots.size())
            pivDegrees.pop_back();
    }
    vector<int> pivDegrees;
    bool insert2(U s) {
        vector<M> d((n + 63) / 64);
        for (U z = s; z; z &= z - 1) {
            U f = s ^ (z & -z);
            assert(live[f]);
            int r = row.at(f);
            assert(r >= 0);
            d[r / 64] |= M(1) << (r % 64);
        }
        for (int k = int(d.size()) - 1; k >= 0; k--)
            while (d[k]) {
                U r = 64 * k + bit_width(d[k]) - 1;
                auto &b = basis2.at(r);
                if (b.empty()) {
                    b = move(d);
                    pivots.push_back(r);
                    return true;
                }
                for (int j = 0; j <= k; j++)
                    d[j] ^= b[j];
            }
        return false;
    }
    bool insert5(U s) {
        vector<int> d(n);
        int sign = 1;
        for (U z = s; z; z &= z - 1) {
            U f = s ^ (z & -z);
            assert(live[f]);
            int r = row.at(f);
            assert(r >= 0);
            d[r] = sign;
            sign = 5 - sign;
        }
        const int inverse[5] = {0, 1, 3, 2, 4};
        for (int r = n - 1; r >= 0; r--)
            if (d[r]) {
                auto &b = basis5.at(r);
                int c = d[r];
                if (b.empty()) {
                    for (int j = 0; j <= r; j++)
                        d[j] = (d[j] * inverse[c]) % 5;
                    b = move(d);
                    pivots.push_back(r);
                    return true;
                }
                for (int j = 0; j <= r; j++)
                    d[j] = (d[j] + (5 - c) * b[j]) % 5;
                assert(!d[r]);
            }
        return false;
    }
    void add(const vector<U> &layer) {
        for (U s : layer) {
            assert(!live.at(s) && row[s] >= 0);
            bool independent = p == 2 ? insert2(s) : insert5(s);
            if (independent)
                pivDegrees.push_back(popcount(s));
            euler += signof(s);
            cells[popcount(s)]++;
            live[s] = 1;
            active.push_back(s);
        }
    }
    int beta() const {
        int b = int(active.size()) - 2 * int(pivots.size());
        assert(b >= abs(euler) && (b - euler) % 2 == 0);
        return b;
    }
    // A pivot from a face of size i contributes to rank(d_i).
    // Size i corresponds to reduced homological degree i-1.
    using Graded = vector<pair<int, int>>;
    Graded graded() const {
        Graded result;
        array<int, 18> ranks{};
        for (int i : pivDegrees)
            ranks[i]++;
        int chk = 0, alt = 0;
        for (U i = 0; i <= 16; i++) {
            int b = cells[i] - ranks[i] - ranks[i + 1];
            assert(b >= 0);
            chk += b;
            alt += i % 2 ? -b : b;
            if (b)
                result.emplace_back(int(i) - 1, b);
        }
        assert(alt == euler && chk == beta());
        return result;
    }
    static string profile(const Graded &v) {
        ostringstream os;
        for (auto [degree, b] : v)
            os << " [" << degree << "," << b << "]";
        return os.str();
    }
};
struct Analysis {
    long long count = 0, bounded = 0;
    map<pair<int, int>, long long> passed;
    set<int> Z;
    vector<M> solutions;
    template <class F> Analysis(const Domain &d, const vector<M> &tags, int field, F report) {
        auto lists = d.bytype(tags);
        Chains chain(field, U(tags.size()), lists);
        chain.add(lists.at(0));
        auto base = chain.snapshot();
        cout << " forced_faces=" << base.first << " possible_faces=" << chain.n;
        d.walk(
            [&](M m) {
                count++;
                int z = chain.euler, b = chain.beta();
                if (field == 5 ? abs(z) > 3 : (abs(z) > 2 || z % 2))
                    return;
                bounded++;
                if (b > (field == 5 ? 3 : 2))
                    return;
                auto profile = Chains::profile(chain.graded());
                Z.insert(z);
                passed[{z, b}]++;
                solutions.push_back(m);
                report(m, z, b, profile);
            },
            [&](U i) {
                auto t = chain.snapshot();
                chain.add(lists.at(i + 1));
                return t;
            },
            [&](auto t) { chain.rollback(t); });
        assert(chain.snapshot() == base);
        cout << " ideals=" << count << " Euler=" << bounded << " pass=" << solutions.size()
             << " (sum,beta):count";
        for (auto [key, amount] : passed)
            cout << " (" << key.first << "," << key.second << "):" << amount;
        cout << "\n";
    }
};
void basics() {
    set<M> codes;
    for (int i = 1; i <= 21; i++)
        assert(codes.insert(canon(table21[i])).second);
    auto base = pins();
    assert(base.yes.size() == 2 && base.no.size() == 8);
    assert(base.below(0) && base.below(1) && base.above(allE));
    // The down-closure of the two positives omits W and U_1.
    assert(!base.below(W()) && !base.below(Ugraph(1)));
    // Even with every complete cut fixed, neither four-block path table
    // need have any active coordinate. Check only their sparsest members.
    Pins family = base;
    family.add(W(), true);
    family.add(circ({1, 2}), true);
    for (int i = 1; i <= 5; i++) {
        family.add(Ugraph(i), true);
        family.add(T(i), false);
    }
    family.check();
    assert(family.yes.size() == 9);
    assert(le(Ugraph(4), table21[1]) && le(Ugraph(5), W()));
    for (M g : family.yes) {
        bool maximal = true;
        for (M h : family.yes)
            if (g != h && le(g, h))
                maximal = false;
        assert(maximal == (g != Ugraph(4) && g != Ugraph(5)));
    }
    // Distinguish both decreasing orientations from the five-query supplement.
    // a_2 is a generator of B_33 up to this explicit relabeling.
    assert(!family.below(table21[2]));
    assert(image(table21[2], perm("2094831567")) == 0x05bbe0838181ULL);
    assert(popcount(circ({1, 4})) == 20 && !family.below(circ({2, 3, 5})));
    assert(!family.below(allE ^ E[0][1]));
    for (string blocks : {"0000112233", "0011112233"}) {
        M path = edges([&](int i, int j) { return abs(blocks[i] - blocks[j]) == 1; });
        assert(!family.below(path));
    }
    cout << "Two examples checked, including zero path tables under complete cuts\n";
    cout << "Nine generators, seven maximal types: a2 rejected, a2 relabeling verified, G235 rejected\n";
    cout << "21 types distinct, ten prescribed graph values consistent\n";
    for (int p : {2, 5}) {
        vector<vector<U>> s = {{0, 1, 2, 3, 4, 5, 6, 7}};
        Chains a(p, 8, s);
        assert(a.beta() == 0); // void
        a.add({0});
        assert(a.beta() == 1); // only the empty face
        a.add({1, 2, 4});
        assert(a.beta() == 2);
        a.add({3, 5, 6});
        assert(a.beta() == 1); // triangle boundary
        a.add({7});
        assert(a.beta() == 0); // full simplex
    }
}
void five() {
    Gr h;
    for (int k = 0; k < 5; k++) {
        P p;
        for (int i : id)
            p[i] = 5 * (i / 5) + (i + k) % 5;
        h.insert(p);
    }
    assert(h == generated(cat.at(36)));
    structure(h, {id}, 5, 1, cat.at(36)[0]);
    auto a = orbs(h);
    assert(a.size() == 9);
    auto tags = kinds(cube(a));
    auto base = pins();
    Domain d(tags, base);
    cout << "C5";
    d.count();
    map<string, int> profiles;
    Analysis run(d, tags, 5, [&](M m, int z, int b, const string &p) {
        assert(z == 0 && b == 0 && p.empty());
        string s;
        for (M g : {W(), circ({1, 2}), circ({1, 3}), circ({1, 4}), circ({1, 5})})
            s += d.chosen(canon(g), m) ? '1' : '0';
        assert(s[0] == '1');
        profiles[s]++;
    });
    assert(d.loc.size() == 46 && d.pos.size() == 6 && d.neg.size() == 24 && d.free.size() == 16);
    assert(run.count == 931 && run.bounded == 107 && run.solutions.size() == 4);
    assert(profiles.size() == 2 && profiles.at("11000") == 2 && profiles.at("10010") == 2);
    cout << "C5 profiles W G12 G13 G14 G15";
    for (auto [t, n] : profiles)
        cout << " " << t << ":" << n;
    cout << "\n";
    for (int m = 0; m <= 3; m++)
        for (int T = -m; T <= m; T += 2)
            if (!(T % 5))
                assert(T == 0 && (m == 0 || m == 2));
}

void nine() {
    // GF(9) = GF(3)[u]/(u^2+1), number a+3b denotes a+bu. 1+u is primitive.
    Gr h, n, cyc;
    P lift = id;
    for (int a = 1; a < 9; a++)
        for (int b = 0; b < 9; b++) {
            P p = id;
            for (int x = 0; x < 9; x++) {
                int r = (a % 3 * (x % 3) + 2 * (a / 3) * (x / 3) + b % 3) % 3;
                int s = (a % 3 * (x / 3) + (a / 3) * (x % 3) + b / 3) % 3;
                p[x] = r + 3 * s;
            }
            h.insert(p);
            if (a == 1)
                n.insert(p);
            if (a == 4 && b == 0)
                lift = p;
        }
    structure(h, n, 72, 9, lift);
    M star = edges([](int, int j) { return j == 9; });
    auto a = orbs(h);
    assert((set<M>(a.begin(), a.end()) == set<M>{star, allE ^ star}));
    assert(canon(star) == canon(T(1)) && canon(star ^ allE) == canon(Ugraph(1)));
    for (int x = 0; x < 9; x++) {
        P p = id;
        for (int i = 0; i < 9; i++)
            p[i] = (i + x) % 9;
        cyc.insert(p);
    }
    structure(cyc, {id}, 9, 1, perm("1234567809"));
    vector<M> b = orbs(cyc);
    assert(b.size() == 5);
    auto it = find(b.begin(), b.end(), star);
    assert(it != b.end());
    b.erase(it);
    cout << "AGL(1,9): 72/9=8; C9 embedding a10 into star+distance images:";
    for (M d : b) {
        P im;
        assert(embed(table21[10], star | d, &im));
        cout << " " << str(im);
    }
    M tri = edges([](int i, int j) { return j < 9 && (j - i) % 3 == 0; });
    P im;
    assert(embed(tri, table21[1], &im));
    cout << "; 3 triangles into a1: " << str(im) << "\n";
    auto raw = cube(b);
    map<M, int> coef;
    for (U s = 0; s < raw.size(); s++)
        coef[canon(raw[s])] += signof(s);
    for (auto it = coef.begin(); it != coef.end();)
        if (it->second % 3 == 0)
            it = coef.erase(it);
        else
            ++it;
    assert(coef.size() == 4 && coef.at(0) == 1 && coef.at(canon(tri)) % 3 == -1);
    assert((coef.at(canon(allE ^ star ^ tri)) + 1) % 3 == 0 && coef.at(canon(allE ^ star)) == 1);
    for (int x = 0; x <= 1; x++)
        for (int y = 0; y <= 1; y++) {
            if ((1 - x - y) % 2)
                continue;
            if (y == 1)
                for (int z = 0; z <= 1; z++)
                    assert((1 - y - 1 - z + x) % 3 != 0);
            else
                assert(x == 1);
        }
    cout << "C9 residues excluding the star: empty +1, 3K3 -1, K333 -1, K9 +1 mod 3\n";
}
void seven() {
    Gr h, n;
    P lift = id;
    for (int a : {1, 2, 4})
        for (int b = 0; b < 7; b++) {
            P p = id;
            for (int x = 0; x < 7; x++)
                p[x] = (a * x + b) % 7;
            h.insert(p);
            if (a == 1)
                n.insert(p);
            if (a == 2 && b == 0)
                lift = p;
        }
    structure(h, n, 21, 7, lift);
    auto a = orbs(h, E[8][9]);
    assert(a.size() == 6);
    auto del = kinds(cube(a)), link = kinds(cube(a, E[8][9]));
    vector<M> tags = del;
    tags.insert(tags.end(), link.begin(), link.end());
    auto p = pins();
    p.add(W(), true);
    p.add(Ugraph(1), true);
    p.add(T(1), false);
    Domain d(tags, p);
    cout << "C7:C3";
    d.count();
    int count = 0;
    vector<string> sols;
    d.visit([&](M m) {
        count++;
        int x = 0, y = 0;
        for (U s = 0; s < del.size(); s++) {
            if (d.chosen(del[s], m))
                x += signof(s);
            if (d.chosen(link[s], m))
                y += signof(s);
        }
        if (x != y || abs(x) + abs(y) > 2)
            return;
        assert(x == 0 && y == 0);
        string s;
        for (M g : {Ugraph(2), T(2), Ugraph(3), sigma()})
            s += d.chosen(canon(g), m) ? '1' : '0';
        sols.push_back(s);
    });
    sort(sols.begin(), sols.end());
    assert(count == 27 && d.pos.size() == 14 && d.neg.size() == 19 && d.free.size() == 7);
    assert((sols == vector<string>{"0010", "1010"}));
    cout << " ideals=" << count << " D=L=0; U2,T2,U3,sigma profiles " << sols[0] << " " << sols[1]
         << "\n";
}
void eight() {
    // Realize GF(8) modulo X^3 + X^2 + 1. The other implementation uses X^3 + X + 1.
    auto xmul = [](int x) { return (x << 1) ^ ((x & 4) ? 13 : 0); };
    Gr h, n;
    P lift = id;
    for (int k = 0; k < 7; k++)
        for (int b = 0; b < 8; b++)
            for (int flip = 0; flip < 2; flip++) {
                P p = id;
                for (int x = 0; x < 8; x++) {
                    int y = x;
                    for (int i = 0; i < k; i++)
                        y = xmul(y);
                    p[x] = y ^ b;
                }
                if (flip)
                    swap(p[8], p[9]);
                h.insert(p);
                if (!k)
                    n.insert(p);
                if (k == 1 && !b && !flip)
                    lift = p;
            }
    structure(h, n, 112, 16, lift);
    auto a = orbs(h, E[8][9]);
    assert(a.size() == 2);
    M k8 = edges([](int, int j) { return j < 8; });
    M k28 = allE ^ k8 ^ E[8][9];
    assert((set<M>(a.begin(), a.end()) == set<M>{k8, k28}));
    assert(le(k8, Ugraph(1)) && canon(k8 | E[8][9]) == canon(Ugraph(2)) &&
           canon(k28) == canon(T(2)));
    for (int x = -2; x <= 2; x++)
        for (int y = -2; y <= 2; y++)
            assert((x - y) % 7 || x == y);
    cout << "AGL(1,8) x C2: 112/16=7; free orbit sizes " << popcount(k8) << "," << popcount(k28)
         << "\n";
    cout << "Branch tuples m0,m1,t0,t1,x(U2):";
    int count = 0;
    for (int i = 0; i <= 2; i++)
        for (int j = 0; j <= 2 - i; j++)
            if ((i + j) % 2 == 0)
                for (int u = 0; u <= 1; u++)
                    if (i % 2 == 0 && (j - 1 + u) % 2 == 0)
                        for (int x = -i; x <= i; x += 2)
                            for (int y = -j; y <= j; y += 2)
                                if (x == y) {
                                    assert(x == 0 && y == 0 && u == 1 && i * j == 0);
                                    count++;
                                    cout << " (" << i << "," << j << "," << x << "," << y << ","
                                         << u << ")";
                                }
    assert(count == 3);
    cout << "\n";
}
Gr normal425() {
    Gr h, n;
    P p = id;
    do {
        int parity = 0;
        for (int i = 4; i < 8; i++)
            for (int j = i + 1; j < 8; j++)
                parity ^= p[i] > p[j];
        if (parity)
            continue;
        for (int flip = 0; flip <= 1; flip++) {
            P x = p;
            for (int i = 0; i < 4; i++)
                x[i] ^= flip;
            h.insert(x);
            if (mul(x, x) == id)
                n.insert(x);
        }
    } while (next_permutation(p.begin() + 4, p.begin() + 8));
    structure(h, n, 24, 8, cat.at(425).back());
    auto gens = cat.at(425);
    assert(generated(gens) == h);
    gens.pop_back();
    assert(generated(gens) == n);
    assert(orbs(h).size() == 14 && orbs(n).size() == 16);
    auto parts = orbs(n);
    cout << "425 H=C2 x A4; P=C2^3 normal; quotient C3. P elements:";
    for (auto x : n)
        cout << " " << str(x);
    cout << "\nP orbits (index,hex mask,edges):\n";
    for (U i = 0; i < parts.size(); i++) {
        cout << i << " " << hex << parts[i] << dec;
        for (int a : id)
            for (int b = a + 1; b < 10; b++)
                if (E[a][b] & parts[i])
                    cout << " " << a << b;
        cout << "\n";
    }
    for (auto mark : {E[0][1], E[8][9]})
        assert(orbs(n, mark).size() == 15);
    return n;
}
struct Atlas {
    array<vector<M>, 2> del, link;
    vector<M> root;
    explicit Atlas(const Gr &p) {
        auto parts = orbs(p);
        auto raw = cube(parts);
        root = kinds(raw);
        assert(set<M>(root.begin(), root.end()).size() == 6208);
        for (int j = 0; j <= 1; j++) {
            M mark = j ? E[8][9] : E[0][1];
            U index = U(find(parts.begin(), parts.end(), mark) - parts.begin());
            assert(index < 16 && parts[index] == mark);
            auto a = orbs(p, mark);
            auto x = cube(a), y = cube(a, mark);
            for (U s = 0; s < x.size(); s++) {
                U low = (1U << index) - 1;
                U t = (s & low) | ((s & ~low) << 1);
                assert(x[s] == raw[t] && y[s] == raw[t | (1U << index)]);
                assert(signof(t) == signof(s) && signof(t | (1U << index)) == -signof(s));
            }
            del[j] = kinds(x);
            link[j] = kinds(y);
        }
        cout << "P: 65536 root subsets, 6208 types; both deletion/link projections and signs "
                "checked\n";
    }
};
struct Link {
    Domain d;
    vector<M> keep;
    Link(const vector<M> &t, const Pins &p, int edge) : d(t, p) {
        cout << "M " << (edge ? "89" : "01") << " present";
        d.count();
        map<pair<int, string>, int> graded;
        Analysis run(d, t, 2, [&](M m, int z, int b, const string &profile) {
            graded[{z, profile}]++;
            if (z == -2) {
                assert(b == 2);
                keep.push_back(m);
            }
        });
        if (!edge) {
            assert(d.free.size() == 47 && run.count == 5414112 && run.Z == set<int>{-2} &&
                   keep.size() == 262);
        } else
            assert(d.free.size() == 35 && keep.size() == 264);
        if (edge) {
            assert(d.pos.size() == 636 && d.neg.size() == 2581);
            assert(run.count == 77250 && run.bounded == 11077 && run.solutions.size() == 1464);
            assert(run.passed.at({0, 0}) == 744 && run.passed.at({2, 2}) == 456);
        } else {
            assert(d.pos.size() == 1336 && d.neg.size() == 3443 && run.bounded == 796806);
        }
        if (edge) {
            assert(graded.at({-2, " [4,2]"}) == 264);
        } else {
            assert(graded.at({-2, " [4,2]"}) == 131 && graded.at({-2, " [6,2]"}) == 131);
        }
        cout << "Passing graded profiles (sum, [reduced degree,beta]):count";
        for (auto [t, n] : graded)
            cout << " (" << t.first << t.second << "):" << n;
        cout << "\n";
    }
};
// Validate joins by the full lower relation on the union of both sets of
// undecided types. Equal graph labels must have equal answers even if the
// isomorphism carrying one to the other moves the marked edge.
vector<pair<M, M>> compatible(const Link &a, const Link &b) {
    auto &f = a.d.free;
    auto &g = b.d.free;
    struct Check {
        U i, j;
        bool fg, gf;
    };
    vector<Check> rules;
    for (U i = 0; i < f.size(); i++)
        for (U j = 0; j < g.size(); j++) {
            bool fg = le(f[i], g[j]), gf = le(g[j], f[i]);
            assert((fg && gf) == (f[i] == g[j]));
            if (fg || gf)
                rules.push_back({i, j, fg, gf});
        }
    vector<pair<M, M>> joined;
    set<M> sa, sb;
    for (M x : a.keep)
        for (M y : b.keep) {
            bool legal = true;
            for (auto r : rules) {
                int u = (x >> r.i) & 1, v = (y >> r.j) & 1;
                if ((r.fg && u < v) || (r.gf && v < u)) {
                    legal = false;
                    break;
                }
            }
            if (legal) {
                joined.emplace_back(x, y);
                sa.insert(x);
                sb.insert(y);
            }
        }
    assert(joined.size() == 120 && rules.size() == 236 && sa.size() == 16 && sb.size() == 60);
    cout << "Cross-embedding rules=" << rules.size() << " viable pairs=" << joined.size()
         << " distinct projections=" << sa.size() << "," << sb.size() << "\n";
    return joined;
}
struct Deletion {
    const Atlas &a;
    map<M, int> initial;
    vector<M> undecided;
    map<int, int> dimensions;
    map<pair<int, int>, int> bthist;
    map<pair<Chains::Graded, Chains::Graded>, int> byDegree;
    int count = 0, euler = 0, survive = 0;
    Deletion(const Atlas &a, const Pins &p) : a(a) {
        for (M g : set<M>(a.root.begin(), a.root.end())) {
            bool y = p.below(g), n = p.above(g);
            assert(!(y && n));
            if (y || n)
                initial.emplace(g, y ? -1 : -2);
            else
                undecided.push_back(g);
        }
        assert(undecided.size() == 88);
        cout << "P root unforced=" << undecided.size() << "\n";
    }
    void extend(const Link &f, M x, const Link &g, M y) {
        Pins given;
        for (U i = 0; i < f.d.free.size(); i++)
            given.add(f.d.free[i], x >> i & 1);
        for (U i = 0; i < g.d.free.size(); i++)
            given.add(g.d.free[i], y >> i & 1);
        given.check();
        assert(given.yes.size() + given.no.size() == 65);
        for (auto c : given.yes)
            assert(!initial.count(c));
        for (auto c : given.no)
            assert(!initial.count(c));
        Domain d(undecided, given);
        d.loc.insert(initial.begin(), initial.end());
        assert(d.loc.size() == 6208);
        dimensions[int(d.free.size())]++;
        for (M c : f.d.free)
            assert(d.loc.at(c) < 0);
        for (M c : g.d.free)
            assert(d.loc.at(c) < 0);
        auto l = d.bytype(a.del[0]), r = d.bytype(a.del[1]);
        for (U i = 1; i < l.size(); i++)
            assert(!l[i].empty() && !r[i].empty());
        Chains A(2, 32768, l), B(2, 32768, r);
        A.add(l[0]);
        B.add(r[0]);
        d.walk(
            [&](M) {
                count++;
                int b0 = A.beta(), b1 = B.beta();
                // Both deltas compute the *same P-root* after subtracting -2.
                assert(A.euler == B.euler);
                if (A.euler != 0 || B.euler != 0)
                    return;
                euler++;
                bthist[{b0, b1}]++;
                byDegree[{A.graded(), B.graded()}]++;
                if (!b0 && !b1)
                    survive++;
            },
            [&](U i) {
                auto t = pair{A.snapshot(), B.snapshot()};
                A.add(l[i + 1]);
                B.add(r[i + 1]);
                return t;
            },
            [&](auto t) {
                A.rollback(t.first);
                B.rollback(t.second);
            });
    }
    void show() {
        cout << "Known at links=65; residual before propagation=23\nRemaining unknowns:pairs";
        for (auto [d, k] : dimensions)
            cout << " " << d << ":" << k;
        cout << "\nDeletion completions=" << count << " Euler=" << euler
             << " both beta zero=" << survive << "\n";
        cout << "(beta_01absent,beta_89absent):count at Euler=0";
        for (auto [t, k] : bthist)
            cout << " (" << t.first << "," << t.second << "):" << k;
        cout << "\n";
        assert(count == 39200 && euler == 2500 && survive == 0);
        const map<int, int> dim = {{12, 20}, {13, 20}, {14, 20}, {15, 20}, {16, 40}};
        const map<pair<int, int>, int> want = {
            {{8, 8}, 1040}, {{16, 16}, 1140}, {{24, 24}, 220}, {{32, 32}, 100}};
        assert(dimensions == dim && bthist == want);
        // Compare every degree on both orbit complexes at each zero-sum completion.
        auto coefficient = [](const Chains::Graded &v, int degree) {
            for (auto [i, b] : v)
                if (i == degree)
                    return b;
            return 0;
        };
        map<int, int> left, right;
        int different = 0, checked = 0;
        for (const auto &[pair, n] : byDegree) {
            const auto &[x, y] = pair;
            left[coefficient(x, 4)] += n;
            right[coefficient(y, 4)] += n;
            checked += n;
            if (x != y) {
                different += n;
                for (int i = -1; i <= 15; i++) {
                    int delta = coefficient(x, i) - coefficient(y, i);
                    assert(delta == (i == 4 ? -2 : i == 6 ? 2 : 0));
                }
            }
            cout << "Grades 01" << Chains::profile(x) << " 89" << Chains::profile(y)
                 << " count " << n << "\n";
        }
        assert(checked == euler && byDegree.size() == 10 && different == 1250);
        assert(left.begin()->first == 2 && right.begin()->first == 4);
        cout << "Degree 4 minima " << left.begin()->first << " " << right.begin()->first
             << " unequal profiles " << different << "\n";
    }
};
void ten(const Atlas &a) {
    auto p = pins(true);
    Link f(a.link[0], p, 0), g(a.link[1], p, 1);
    Deletion d(a, p);
    auto pairs = compatible(f, g);
    for (auto [x, y] : pairs)
        d.extend(f, x, g, y);
    d.show();
}

int main() {
    cout << unitbuf;
    input();
    basics();
    five();
    nine();
    seven();
    eight();
    auto p = normal425();
    Atlas a(p);
    ten(a);
    cout << "PASS ten prescribed values, full augmented boundaries\n";
}
