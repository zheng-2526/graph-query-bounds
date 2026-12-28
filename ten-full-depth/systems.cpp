// Appendix. Exhaustive classification of sublists, independent of verify.cpp.
// C++20, standard library only.
// Run in the directory containing truth21.tsv and witnesses.txt.
// Group permutations are from Wu and Peng, revision d22958328e,
// data/groups10.tsv and data/stabilizers10.tsv. See LICENSE-Wu-Peng.txt.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Mask = uint64_t;
constexpr Mask all = (Mask(1) << 45) - 1;
void require(bool b, string s) {
    if (!b)
        throw runtime_error(s);
}
Mask edge[10][10];
vector<pair<int, int>> endpoints;
array<Mask, 22> pin;
array<Mask, 6> u, cut;
Mask g12, g13, g14, g15, w;
Mask scorpion;
const vector<int> common = {1, 4, 9, 10, 11, 14, 15, 16, 18, 19, 20, 21};
unsigned bit(int i) {
    require(i >= 1 && i <= 21, "index");
    return 1u << (i - 1);
}
unsigned pinset(const vector<int> &list) {
    unsigned x = 0;
    for (int i : list)
        x |= bit(i);
    return x;
}
void input() {
    for (int i = 0; i < 10; i++)
        for (int j = i + 1; j < 10; j++) {
            edge[i][j] = edge[j][i] = Mask(1) << endpoints.size();
            endpoints.emplace_back(i, j);
        }
    for (int k = 1; k <= 5; k++) {
        for (int i = 0; i < k; i++)
            for (int j = k; j < 10; j++)
                cut[k] |= edge[i][j];
        u[k] = all ^ cut[k];
    }
    auto circ = [](string d) {
        Mask z = 0;
        for (auto [i, j] : endpoints)
            if (d.find(char('0' + min(j - i, 10 + i - j))) != string::npos)
                z |= edge[i][j];
        return z;
    };
    g12 = circ("12");
    g13 = circ("13");
    g14 = circ("14");
    g15 = circ("15");
    w = circ("245");
    ifstream file("truth21.tsv");
    string head;
    getline(file, head);
    for (int i = 1; i <= 21; i++) {
        int x, m;
        string c;
        require(bool(file >> x >> hex >> pin[i] >> dec >> m >> c), "read pins");
        require(x == (i <= 7) && popcount(pin[i]) == m && pin[i] <= all, "pin format");
    }
    require(!(file >> head), "pin count");
    // Literal star with seven leaves and a path of length two from the center.
    Mask star = edge[8][9];
    for (int j = 1; j <= 8; j++)
        star |= edge[0][j];
    require(popcount(star) == 9, "subdivided star size");
    scorpion = star;
}

struct Graph {
    Mask z;
    array<unsigned, 10> adj{}, deg{};
    array<Mask, 10> signature{};
    explicit Graph(Mask g) : z(g) {
        require(g <= all, "edge mask");
        for (auto [i, j] : endpoints)
            if (g & edge[i][j]) {
                adj[i] |= 1u << j;
                adj[j] |= 1u << i;
            }
        for (int i = 0; i < 10; i++)
            deg[i] = popcount(adj[i]);
        for (int i = 0; i < 10; i++) {
            Mask s = Mask(deg[i]) << 40;
            for (int j = 0; j < 10; j++)
                if (adj[i] >> j & 1)
                    s += Mask(1) << (4 * deg[j]);
            signature[i] = s;
        }
        sort(signature.begin(), signature.end());
    }
    // Inject vertices, updating each remaining domain using the assigned image.
    bool embeds(const Graph &host) const {
        if (!(z & ~host.z))
            return true;
        if (popcount(z) > popcount(host.z))
            return false;
        if (popcount(z) == popcount(host.z) && signature != host.signature)
            return false;
        for (int i = 0; i < 10; i++)
            if ((signature[i] >> 40) > (host.signature[i] >> 40))
                return false;
        array<unsigned, 10> start{};
        for (int i = 0; i < 10; i++)
            for (int j = 0; j < 10; j++)
                if (deg[i] <= host.deg[j])
                    start[i] |= 1u << j;
        auto go = [&](auto &&self, unsigned rest, array<unsigned, 10> cand) -> bool {
            if (!rest)
                return true;
            int x = -1, best = 1000;
            unsigned possible = 0;
            for (unsigned r = rest; r; r &= r - 1) {
                int v = countr_zero(r);
                if (!cand[v])
                    return false;
                possible |= cand[v];
                int cost = 20 * popcount(cand[v]) - int(deg[v]);
                if (cost < best) {
                    x = v;
                    best = cost;
                }
            }
            if (popcount(possible) < popcount(rest))
                return false;
            rest ^= 1u << x;
            for (unsigned r = cand[x]; r; r &= r - 1) {
                int y = countr_zero(r);
                auto next = cand;
                for (unsigned t = rest; t; t &= t - 1) {
                    int v = countr_zero(t);
                    next[v] &= (adj[x] >> v & 1) ? host.adj[y] : ~(1u << y);
                }
                if (self(self, rest, next))
                    return true;
            }
            return false;
        };
        return go(go, 1023u, start);
    }
};
using Family = vector<Graph>;
bool accepted(const Graph &g, const Family &f) {
    for (auto &h : f)
        if (g.embeds(h))
            return true;
    return false;
}
bool rejected(const Graph &g, const Family &f) {
    for (auto &h : f)
        if (h.embeds(g))
            return true;
    return false;
}
Family types;
map<array<Mask, 10>, vector<int>> buckets;
int class_id(Mask z) {
    Graph h(z);
    auto &v = buckets[h.signature];
    for (int i : v)
        if (h.embeds(types[i]))
            return i; // same degree sequence gives the same edge count
    int i = int(types.size());
    v.push_back(i);
    types.push_back(h);
    return i;
}

using Generators = vector<string>;
Generators catalogue(int id) {
    switch (id) {
    case 36:
        return {"1234067895"};
    case 43:
        return {"1032546789", "2345017869"};
    case 51:
        return {"1204536789", "0213547689"};
    case 56:
        return {"1204537869", "0213546879"};
    case 82:
        return {"1032456789", "0123547689", "0123675498"};
    case 103:
        return {"1032456789", "0123547698", "2301458967"};
    case 166:
        return {"1032456789", "0132546789", "2345017869"};
    case 173:
        return {"1032456789", "2301546789", "0123457869"};
    case 425:
        return {"1032456789", "0123547689", "0123674589", "0123467589"};
    // For these four source actions the numbers are the ambient entries.
    // Marked rows use the conjugates at 01 in stabilizers10.tsv.
    case 76:
        return {"1023456789", "0132547698", "0145238967"};
    case 77:
        return {"1023456789", "0132547698", "0145328976"};
    case 333:
        return {"1032456789", "0123547689", "2301674589", "4567012398"};
    case 58:
        return {"0134567829"};
    default:
        throw runtime_error("unknown action");
    }
}
string compose(string p, const string &q) {
    for (char &c : p)
        c = q[c - '0'];
    return p;
}
vector<string> generate(const Generators &a) {
    vector<string> g = {"0123456789"};
    for (auto p : a) {
        sort(p.begin(), p.end());
        require(p == "0123456789", "permutation");
    }
    for (size_t j = 0; j < g.size(); j++)
        for (auto &p : a) {
            auto y = compose(g[j], p);
            if (find(g.begin(), g.end(), y) == g.end())
                g.push_back(y);
        }
    return g;
}
// mode -1 root, 0 deletion of 01, 1 link at 01.
struct Cube {
    int id;
    vector<Mask> orbits;
    vector<int> classes;
    Cube(int number, int order, int n, int mode = -1, int normal_order = 0) : id(number) {
        Generators a = catalogue(id);
        auto g = generate(a);
        require(int(g.size()) == order, "order");
        for (const auto &u : g)
            for (const auto &v : g) {
                require(find(g.begin(), g.end(), compose(u, v)) != g.end(), "group closure");
            }
        if (normal_order) {
            a.pop_back();
            auto normal = generate(a);
            require(int(normal.size()) == normal_order, "normal subgroup order");
            require(normal_order == 3 || has_single_bit(unsigned(normal_order)), "p-group");
            require(order == normal_order * 2 || order == normal_order * 3, "prime quotient");
            for (auto &p : g) {
                set<string> left, right;
                for (auto &q : normal) {
                    left.insert(compose(p, q));
                    right.insert(compose(q, p));
                }
                require(left == right, "normal subgroup");
            }
        } else
            require(has_single_bit(unsigned(order)) || order == 7 || order == 5, "prime power");
        set<Mask> distinct;
        for (auto [i, j] : endpoints) {
            Mask m = 0;
            for (auto &p : g)
                m |= edge[p[i] - '0'][p[j] - '0'];
            distinct.insert(m);
        }
        if (mode >= 0)
            require(distinct.erase(1) == 1, "01 is a singleton");
        orbits.assign(distinct.begin(), distinct.end());
        require(int(orbits.size()) == n, "orbit count");
        for (unsigned z = 0; z < (1u << n); z++) {
            Mask h = mode == 1 ? 1 : 0;
            for (unsigned t = z; t; t &= t - 1)
                h |= orbits[countr_zero(t)];
            classes.push_back(class_id(h));
        }
    }
    // A zero mark means the root. Otherwise use the sign on free orbits only.
    template <class Fn> void each(Mask mark, int answer, Fn fn) const {
        unsigned b = 0;
        if (mark) {
            auto it = find(orbits.begin(), orbits.end(), mark);
            require(it != orbits.end() && popcount(mark) == 1, "singleton");
            b = 1u << (it - orbits.begin());
        }
        for (unsigned i = 0; i < classes.size(); i++)
            if (int(bool(i & b)) == answer)
                fn(classes[i], (popcount(i & ~b) % 2) ? -1 : 1);
    }
};
vector<Cube> nine, cores;

void build() {
    nine.emplace_back(36, 5, 9);
    nine.emplace_back(43, 6, 9, -1, 2);
    nine.emplace_back(51, 6, 14, -1, 3);
    nine.emplace_back(56, 6, 12, -1, 3);
    nine.emplace_back(82, 8, 13);
    nine.emplace_back(103, 8, 12);
    nine.emplace_back(166, 12, 8, -1, 4);
    nine.emplace_back(173, 12, 12, -1, 4);
    nine.emplace_back(425, 24, 14, -1, 8);
    cores.emplace_back(76, 8, 12, 1);
    cores.emplace_back(77, 8, 10, 1);
    cores.emplace_back(333, 16, 8);
    cores.emplace_back(58, 7, 8, 0);
}

// H, F, G from sections 3 and 4 of Forced graphs and Hamming distance
// in ten-vertex evasiveness. The three lists may intersect.
array<set<int>, 3> lists;
void make_lists() {
    Mask a = 0, b = 0, A[10]{}, B[10]{}, M[3]{};
    for (int i = 0; i < 3; i++) {
        a |= edge[i][(i + 1) % 3];
        b |= edge[i + 3][(i + 1) % 3 + 3];
        for (int j = 6; j < 10; j++) {
            A[j] |= edge[i][j];
            B[j] |= edge[i + 3][j];
        }
        for (int j = 0; j < 3; j++)
            M[j] |= edge[i][3 + (i + j) % 3];
    }
    Mask x = edge[6][8], y = edge[6][9], z = edge[7][8], v = edge[7][9], e = edge[8][9];
    for (Mask k : {a, x, z, A[7], A[8], A[9], B[6], B[7], B[9], M[1]})
        lists[0].insert(class_id(b | y | v | e | A[6] | B[8] | M[0] | k));
    for (Mask h : {y, z, A[8], B[9]})
        for (Mask k : {x, v, A[6], A[9], B[7], B[8], M[1], M[2]})
            lists[1].insert(class_id(a | b | e | A[7] | B[6] | M[0] | h | k));
    for (Mask h : {a, b, A[6], B[7]})
        for (Mask j : {M[0], M[2]})
            for (Mask k : {x, y, z, v, A[8], A[9], B[8], B[9]})
                lists[2].insert(class_id(e | A[7] | B[6] | M[1] | h | j | k));
    require(lists[0].size() == 10 && lists[1].size() == 12 && lists[2].size() == 8, "lists");
}

// Rank of the direct sum of all augmented boundary maps, modulo p.
int total_betti(const Cube &c, const vector<int> &labels, int p) {
    vector<map<unsigned, int>> pivots(c.classes.size());
    int faces = 0, rank = 0;
    for (unsigned s = 0; s < c.classes.size(); s++)
        if (labels[c.classes[s]]) {
            ++faces;
            map<unsigned, int> col;
            int sign = 1;
            for (unsigned r = s; r; r &= r - 1) {
                unsigned t = s ^ (r & -r);
                require(labels[c.classes[t]], "closed complex");
                col[t] = sign;
                sign = p - sign;
            }
            while (!col.empty()) {
                auto [i, x] = *col.rbegin();
                if (pivots[i].empty()) {
                    int inverse = 1;
                    while (inverse * x % p != 1)
                        ++inverse;
                    for (auto [j, v] : col)
                        pivots[i][j] = v * inverse % p;
                    ++rank;
                    break;
                }
                for (auto [j, v] : pivots[i]) {
                    int newval = (col[j] + p * p - v * x) % p;
                    if (newval)
                        col[j] = newval;
                    else
                        col.erase(j);
                }
            }
        }
    return faces - 2 * rank;
}
vector<unsigned> discrepancies[2];
void witness(unsigned diff, const Family &hosts) {
    for (size_t j = 0; j < hosts.size(); j++)
        for (size_t i = 0; i < hosts.size(); i++)
            if (i != j)
                require(!hosts[i].embeds(hosts[j]), "not maximal");
    unsigned delta = 0;
    for (int i = 1; i <= 21; i++)
        if (accepted(Graph(pin[i]), hosts) != (i <= 7))
            delta |= bit(i);
    require(delta == diff, "actual discrepancy");
    // On each of the two path orders every value is zero. It suffices to
    // check the member with no internal edges, since all other members contain it.
    for (string blocks : {"0000112233", "0011112233"}) {
        Mask z = 0;
        for (auto [i, j] : endpoints)
            if (abs(blocks[i] - blocks[j]) == 1)
                z |= edge[i][j];
        require(!accepted(Graph(z), hosts), "path table");
    }
    for (int k = 1; k <= 5; k++)
        require(accepted(Graph(u[k]), hosts) && !accepted(Graph(cut[k]), hosts), "cuts");
    for (Mask z : {w, g12})
        require(accepted(Graph(z), hosts), "positive profile");
    for (Mask z : {g13, g14, g15, scorpion, cut[2] ^ edge[0][2], cut[4] ^ edge[0][4]})
        require(!accepted(Graph(z), hosts), "negative profile");
    vector<int> y;
    for (auto &g : types)
        y.push_back(accepted(g, hosts));
    array<int, 3> hits{};
    for (int l = 0; l < 3; l++) {
        for (int i : lists[l])
            hits[l] += y[i];
        require(hits[l] > 0, "cochain list");
    }
    int rootcount = 0, pairs = 0, exception = 0;
    for (auto &c : nine) {
        auto sum = [&](Mask mark, int ans) {
            int v = 0;
            c.each(mark, ans, [&](int i, int sign) { v += sign * y[i]; });
            return v;
        };
        require(!sum(0, 0), "root");
        ++rootcount;
        for (auto m : c.orbits)
            if (popcount(m) == 1) {
                ++pairs;
                int d = sum(m, 0), l = sum(m, 1);
                require(d == l, "branch difference");
                if (c.id == 173) {
                    require(m == edge[4][5], "173 mark");
                    exception = d;
                } else
                    require(!d, "first-edge test");
            }
    }
    require(rootcount == 9 && pairs == 10, "coverage");
    require(bool(diff & bit(13)) == bool(exception), "173 distinction");
    for (auto &c : cores)
        require(!total_betti(c, y, c.id == 58 ? 7 : 2), "four core actions");
    discrepancies[0].push_back(diff);
    if (!exception)
        discrepancies[1].push_back(diff);
    cout << "hosts=" << hosts.size() << " HFG=" << hits[0] << "," << hits[1] << "," << hits[2]
         << " D173=L173=" << exception << " flipped";
    for (int i = 1; i <= 21; i++)
        if (diff & bit(i))
            cout << ' ' << i;
    cout << '\n';
}

// Check each counterexample even with the extra test D_425,01 = 0.
// The d-only example is needed just for level 1.
void omitted(const string &label, const Family &hosts) {
    vector<int> extra;
    array<int, 4> expected{};
    if (label == "drop-L") {
        extra = {13};
        expected[1] = -8;
    } else if (label == "drop-R") {
        extra = {2, 12, 13, 17};
        expected[2] = 4;
    } else {
        require(label == "drop-d", "counterexample label");
        expected[3] = 1;
    }
    auto check = [&](Mask g, bool b) {
        require(accepted(Graph(g), hosts) == b, "counterexample graph value");
    };
    for (Mask g : {w, u[1], u[2], u[3]})
        check(g, true);
    for (Mask g : {cut[1], scorpion})
        check(g, false);
    unsigned selected = pinset(common);
    if (label == "drop-R")
        selected ^= bit(9) | bit(11); // only the common ten
    selected |= pinset(extra);
    for (int i = 1; i <= 21; i++)
        if (selected & bit(i))
            check(pin[i], i <= 7);
    for (size_t j = 0; j < hosts.size(); j++)
        for (size_t i = 0; i < hosts.size(); i++)
            if (i != j)
                require(!hosts[i].embeds(hosts[j]), "counterexample maximality");
    auto calc = [&](const Cube &c, Mask mark, int answer) {
        int v = 0;
        c.each(mark, answer, [&](int k, int sign) { v += sign * accepted(types.at(k), hosts); });
        return v;
    };
    array<int, 4> values = {calc(nine[8], 1, 0), calc(nine[8], 1, 1), calc(nine[8], edge[8][9], 0),
                            calc(nine[7], edge[4][5], 0)};
    require(values == expected, "counterexample sums");
    cout << label << " hosts=" << hosts.size() << " S0,L,R,d";
    for (int x : values)
        cout << " " << x;
    cout << "\n";
}
void read_witnesses() {
    ifstream f("witnesses.txt");
    string s;
    require(bool(getline(f, s)), "header");
    set<string> seen;
    while (getline(f, s)) {
        istringstream row(s);
        string label;
        require(bool(row >> label) && seen.insert(label).second, "line");
        Family hosts;
        Mask g;
        while (row >> hex >> g)
            hosts.emplace_back(g);
        require(!hosts.empty() && row.eof(), "data");
        if (label.starts_with("drop-")) {
            omitted(label, hosts);
            continue;
        }
        replace(label.begin(), label.end(), ',', ' ');
        istringstream bits(label);
        unsigned v = 0;
        int j;
        while (bits >> j)
            v |= bit(j);
        require(v && bits.eof(), "discrepancy label");
        witness(v, hosts);
    }
    require(seen.size() == 20 && discrepancies[0].size() == 17 && discrepancies[1].size() == 14,
            "witness count");
    for (auto &sets : discrepancies) {
        for (size_t i = 0; i < sets.size(); i++)
            for (size_t j = 0; j < sets.size(); j++)
                if (i != j)
                    require((sets[i] & sets[j]) != sets[i], "incomparable discrepancies");
    }
    cout << "All 17 witnesses pass level 0 strong tests and both path tables are zero.\n";
}

using Coefficients = array<int, 4>;
vector<Coefficients> coeff;
struct Slot {
    int id = 0;
    Coefficients c{};
};
void prepare() {
    coeff.resize(types.size());
    int j = 0;
    for (int b : {0, 1}) {
        nine[8].each(1, b, [&](int k, int s) { coeff[k][j] += s; });
        ++j;
    }
    nine[7].each(edge[4][5], 0, [&](int k, int s) { coeff[k][2] += s; });
    nine[8].each(edge[8][9], 0, [&](int k, int s) { coeff[k][3] += s; });
}
// Support includes S0 for comparison. We never filter on S0.
// Vector order: S0, L, d (mod 2, zero at level 0), R.
void test(unsigned mask, int stage) {
    Family yes, no;
    for (Mask g : {w, u[1], u[2], u[3]})
        yes.emplace_back(g);
    for (Mask g : {cut[1], scorpion})
        no.emplace_back(g);
    for (int i = 1; i <= 21; i++)
        if (mask & bit(i))
            (i <= 7 ? yes : no).emplace_back(pin[i]);
    for (const auto &g : yes)
        require(!rejected(g, no), "anchors");
    Coefficients base{};
    vector<Slot> unknown;
    for (size_t j = 0; j < types.size(); j++) {
        auto v = coeff[j];
        v[2] = stage ? v[2] % 2 : 0;
        if (v == Coefficients{})
            continue;
        if (accepted(types[j], yes)) {
            for (int k = 0; k < 4; k++)
                base[k] += v[k];
        } else if (!rejected(types[j], no))
            unknown.push_back({int(j), v});
    }
    sort(unknown.begin(), unknown.end(),
         [](auto &x, auto &y) { return popcount(types[x.id].z) < popcount(types[y.id].z); });
    int n = int(unknown.size());
    require(n <= 62, "size");
    vector<Mask> need(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            if (types[unknown[j].id].embeds(types[unknown[i].id]))
                need[i] |= Mask(1) << j;
    long long count = 0, both = 0, pass = 0;
    auto go = [&](auto &&self, int i, Mask included, Coefficients vals) -> void {
        if (i == n) {
            count++;
            if (!vals[1] && !vals[3]) {
                both++;
                if (!(vals[2] % 2))
                    pass++;
            }
            return;
        }
        self(self, i + 1, included, vals);
        if (!(need[i] & ~included)) {
            for (int j = 0; j < 4; j++)
                vals[j] += unknown[i].c[j];
            self(self, i + 1, included | (Mask(1) << i), vals);
        }
    };
    go(go, 0, 0, base);
    cout << stage << ":";
    for (int i = 1; i <= 21; i++)
        if (mask & bit(i))
            cout << ' ' << i;
    cout << " unpinned=" << n << " ideals=" << count << " L=R=0:" << both << " pass=" << pass
         << '\n';
    require(pass == 0, "undischarged hitting set");
}
int main() {
    input();
    build();
    make_lists();
    set<int> table;
    for (int i = 1; i <= 21; i++)
        table.insert(class_id(pin[i]));
    require(table.size() == 21, "distinct table entries");
    read_witnesses();
    prepare();
    for (int s : {0, 1}) {
        auto hit = [&](unsigned x) {
            for (unsigned d : discrepancies[s])
                if (!(d & x))
                    return false;
            return true;
        };
        int total = 0, small = 0;
        array<int, 22> bysize{};
        for (unsigned x = 0; x < (1u << 21); x++)
            if (hit(x)) {
                total++;
                bysize[popcount(x)]++;
                bool minimal = true;
                for (unsigned r = x; r; r &= r - 1)
                    if (hit(x ^ (r & -r)))
                        minimal = false;
                if (minimal) {
                    unsigned ten = pinset(common) ^ (bit(9) | bit(11));
                    require((x & ten) == ten, "ten entries necessary at this level");
                    test(x, s);
                    small++;
                }
            }
        require(small == (s ? 5 : 7) && total == (s ? 896 : 608), "counts");
        require(bysize[s ? 12 : 13] == (s ? 1 : 2), "minimum multiplicity");
        for (int j = 0; j < (s ? 12 : 13); j++)
            require(bysize[j] == 0, "minimum size");
        cout << "stage=" << s << " excluded=" << total << " minimal=" << small << " by size:";
        for (int i = 0; i <= 21; i++)
            if (bysize[i])
                cout << ' ' << i << '=' << bysize[i];
        cout << '\n';
    }
    cout << "PASS both levels, all sublists\n";
}
