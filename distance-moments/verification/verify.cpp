// A first-moment refinement of the ten-vertex distance bound.
// Verify the extra finite claims, starting with the two forced lists.
// Compile as C++20. All checks remain active with NDEBUG defined.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
using Mask = uint64_t;
using Sum = int64_t;
static_assert(sizeof(int) >= 4);
constexpr int n = 10, fac = 3628800, limit = 25200;
constexpr unsigned all = (1u << n) - 1;
void check(bool ok, const char* why) {
    if (!ok) { cerr << "Failed: " << why << '\n'; exit(1); }
}

/* The following notice applies to the sixteen Wu-Peng B16 data masks
   below, from data/facets_model400_BI.txt at revision 41e234fe.
   The full source and revision are linked in the accompanying note.

MIT License

Copyright (c) 2026 Peiwei Wu and Qian Peng

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/
constexpr Mask base[] = {
    0x1d98c3070783, 0x0956ba7574ba, 0x1ffffffffe00, 0x1ffffffe0001,
    0x1fffff000203, 0x1fffc0020607, 0x0525eeb98001, 0x1524eab08101,
    0x16ad400e6584, 0x16cc99686180, 0x16ccd8626180, 0x19ad400e6584,
    0x1c3db4208100, 0x1f8055a47190, 0x1f8911880618, 0x1ff700061424
};

// Lexicographic edge order, least significant bit first.
int left_end[45], right_end[45];
Mask edge[n][n];
struct Graph {
    unsigned adj[n]{};
    explicit Graph(Mask g) {
        for (; g; g &= g-1) {
            int e = countr_zero(g), u = left_end[e], v = right_end[e];
            adj[u] |= 1u << v; adj[v] |= 1u << u;
        }
    }
    bool connected() const {
        unsigned seen = 1, pending = 1;
        while (pending) {
            unsigned s = adj[countr_zero(pending)];
            pending = (pending & (pending-1)) | (s & ~seen);
            seen |= s;
        }
        return seen == all;
    }

    // At each step take a vertex of least color. Refine by adjacency to it.
    // Twins give identical branches. Count their multiplicities exactly.
    Mask code = ~Mask(0);
    int aut = 0, order[n]{};
    void label(unsigned free, array<Mask,n> colors, int ways) {
        int d = n - popcount(free);
        if (!free) {
            Mask g = 0;
            for (int i=0; i<n; ++i) for (int j=0; j<i; ++j)
                if (adj[order[i]] >> order[j] & 1u) g |= edge[i][j];
            if (g < code) { code = g; aut = 0; }
            if (g == code) aut += ways;
            return;
        }
        Mask low = ~Mask(0);
        for (unsigned z=free; z; z &= z-1) low = min(low,colors[countr_zero(z)]);
        for (unsigned z=free; z;) {
            int i = countr_zero(z);
            z &= z-1;
            if (colors[i] != low) continue;
            int copies = 1;
            for (unsigned r=z; r; r &= r-1) {
                int j = countr_zero(r);
                if (colors[j] == low && !((adj[i]^adj[j]) & ~((1u<<i)|(1u<<j)))) {
                    ++copies; z ^= 1u << j;
                }
            }
            order[d] = i;
            auto next = colors;
            unsigned rem = free ^ (1u<<i);
            for (unsigned r=rem; r; r &= r-1) {
                int j = countr_zero(r);
                next[j] = 2*colors[j] + ((adj[i]>>j)&1u);
            }
            label(rem,next,ways*copies);
        }
    }
    Mask canonical() {
        // Degree and a histogram of neighbor degrees in 4-bit fields.
        array<Mask,n> colors{};
        for (int i=0; i<n; ++i) {
            colors[i] = Mask(popcount(adj[i])) << 40;
            for (unsigned z=adj[i]; z; z &= z-1)
                colors[i] += Mask(1) << (4*popcount(adj[countr_zero(z)]));
        }
        label(all,colors,1);
        check(aut && fac%aut == 0,"automorphism count");
        return code;
    }
};

struct Entry { unsigned tags; int weight; Mask odd; };
unordered_map<Mask,Entry> layer[46];
constexpr unsigned old = 1, forcedW = 2;
unsigned witness[2];
void insert_host(Mask g, unsigned tags) {
    Graph c(g);
    if (!c.connected()) return;
    Mask h = c.canonical();
    auto &t = layer[popcount(g)][h];
    t.tags |= tags;
    t.weight = fac / c.aut;
}

void initialize() {
    Mask W = 0;
    for (int i=0,k=0; i<n; ++i) for (int j=i+1; j<n; ++j,++k) {
        left_end[k] = i; right_end[k] = j;
        edge[i][j] = edge[j][i] = Mask(1)<<k;
        int d = min(j-i,n+i-j);
        if (d==2 || d==4 || d==5) W |= edge[i][j];
    }
    check(base[1] == W,"W");
    for (int j=1; j<=5; ++j) {
        bool covered = false;
        for (unsigned s=0; s<=all; ++s) if (popcount(s)==j) {
            Mask g = 0;
            for (int e=0; e<45; ++e)
                if (!(((s>>left_end[e])^(s>>right_end[e]))&1u)) g |= Mask(1)<<e;
            for (Mask h : base) if (!(g & ~h)) covered = true;
        }
        check(covered,"disconnected graphs");
    }
    vector<pair<int,int>> removable;
    for (Mask h : base) {
        insert_host(h,old | (h==W ? forcedW : 0u));
        Graph c(h);
        if (c.connected() && h!=W && popcount(h)%2) {
            c.canonical();
            removable.emplace_back(popcount(h),fac/c.aut);
        }
    }
    sort(removable.begin(),removable.end());
    check(removable==vector<pair<int,int>>{{15,604800},{19,453600}},"odd generators");
    for (auto [m,w] : removable) check(w%15==0 && (m-10)*w%50400==0,"odd removal");

    // Lists F and G, equations (2) and (3) of the companion paper.
    Mask a=0,b=0,A[n]{},B[n]{},M[3]{};
    for (int i=0; i<3; ++i) {
        a |= edge[i][(i+1)%3]; b |= edge[3+i][3+(i+1)%3];
        for (int j=6; j<10; ++j) { A[j] |= edge[i][j]; B[j] |= edge[i+3][j]; }
        for (int j=0; j<3; ++j) M[j] |= edge[i][3+(i+j)%3];
    }
    Mask s = edge[8][9]|A[7]|B[6], c = s|a|b|M[0], r = s|M[1];
    set<Mask> f,g;
    for (Mask u : {edge[6][9],edge[7][8],A[8],B[9]})
        for (Mask v : {edge[6][8],edge[7][9],A[6],A[9],B[7],B[8],M[1],M[2]})
            f.insert(Graph(c|u|v).canonical());
    for (Mask u : {a,b,A[6],B[7]}) for (Mask v : {M[0],M[2]})
        for (Mask w : {edge[6][8],edge[6][9],edge[7][8],edge[7][9],A[8],A[9],B[8],B[9]})
            g.insert(Graph(r|u|v|w).canonical());
    check(f.size()==12 && g.size()==8,"list sizes");
    unsigned tag = 4;
    // Bits 0,1 stand for B16 and W. Bits 2..13 and 14..21 label F and G.
    auto seed = [&](const set<Mask>& list, Mask rep, int pos) {
        Mask target = Graph(rep).canonical();
        for (Mask h : list) {
            check(Graph(h).connected(),"connected host");
            if (h==target) witness[pos]=tag;
            insert_host(h,tag);
            tag <<= 1;
        }
        check(witness[pos]!=0,"specified pair");
    };
    seed(f,0x1508c7284a47,0);
    seed(g,0x1108842a5a4f,1);
}

Sum baseline() {
    // Propagate membership tags through all connected single-edge deletions.
    for (int m=45; m>9; --m)
        for (auto [h,t] : layer[m]) for (Mask z=h; z; z &= z-1)
            insert_host(h^(z&-z),t.tags);
    unsigned selected = witness[0] | witness[1];
    Sum pair_cost[12][8]{}, even=0, odd=0;
    Sum m0=362880, m1=45*40320;  // disconnected graphs
    int old_count=0, y_count=0, least=fac;
    for (int m=9; m<=45; ++m) {
        for (auto [h,t] : layer[m]) {
            if (!(t.tags&old) && (m&1))
                for (int i=0; i<12; ++i) for (int j=0; j<8; ++j)
                    if (t.tags & ((4u<<i)|(4u<<(12+j)))) pair_cost[i][j]+=t.weight;
        }
        erase_if(layer[m],[&](const auto& x){return !(x.second.tags&(old|selected));});
        for (auto [h,t] : layer[m]) {
            ++y_count;
            if (t.tags&old) ++old_count;
            else ((m&1) ? odd : even) += t.weight;
            if (!(m&1) && !(t.tags&(forcedW|selected))) least=min(least,t.weight);
            Sum signed_weight = (m&1) ? -t.weight : t.weight;
            m0 += signed_weight; m1 += m*signed_weight;
        }
    }
    vector<Sum> sorted;
    for (auto& row : pair_cost) for (Sum q : row) sorted.push_back(q);
    sort(sorted.begin(),sorted.end());
    check(sorted[0]==339494400 && sorted[1]==361267200 && sorted[0]==odd,"odd unions");
    check(least==50400 && old_count==55588 && y_count==55856,"baseline");
    check(even==339292800,"added even labels");
    Sum base0=m0-even+odd;
    check(base0==-254192400 && m0==-254394000 && m1==-3085462800LL,"moments");
    check((-m0)%15==0 && (10*m0-m1)%50400==limit,"centered residue");
    cout<<"F/G pairs, least and second odd union: "<<sorted.size()<<' '<<sorted[0]<<' '<<sorted[1]<<'\n'
        <<"Connected types in B16 and Y: "<<old_count<<' '<<y_count<<'\n'
        <<"Minimum unforced even weight: "<<least<<'\n'
        <<"Added even and odd labels: "<<even<<' '<<odd<<'\n'
        <<"M0(B16), M0(Y), M1(Y): "<<base0<<' '<<m0<<' '<<m1<<'\n'
        <<"Centered deficit and residue: "<<10*m0-m1<<' '<<(10*m0-m1)%50400<<'\n';
    check(sorted[1]>=odd+limit,"runner-up");
    return 2*(odd+limit)-base0;
}

void extensions() {
    // Attach a leaf to one representative of each smaller tree.
    map<Mask,Mask> trees{{0,0}};
    for (int i=1; i<n; ++i) {
        map<Mask,Mask> next;
        for (auto [code,h] : trees) for (int j=0; j<i; ++j) {
            Mask t=h|edge[i][j];
            next[Graph(t).canonical()]=t;
        }
        trees.swap(next);
    }
    check(trees.size()==106,"trees");

    Mask star = Graph((Mask(1)<<9)-1).canonical(), star_bit=0;
    vector<int> price;
    map<int,int> zero, positive, divisor;
    // At the start of layer m, layer[m-1] is complete for cost < limit.
    for (int m=9; m<=45; ++m) {
        auto offer = [&](Mask g) {
            Graph c(g);
            Mask h=c.canonical();
            int w=fac/c.aut;
            if (layer[m].contains(h) || ((m&1) && w>=limit)) return;
            // The union of the odd types below the connected deletions,
            // together with the type itself if odd, gives the exact cost.
            Mask required=0;
            for (Mask z=g; z; z &= z-1) {
                Graph q(g^(z&-z));
                if (!q.connected()) continue;
                auto it=layer[m-1].find(q.canonical());
                if (it==layer[m-1].end()) return;
                required |= it->second.odd;
            }
            int cost=(m&1) ? w : 0;
            for (Mask z=required; z; z &= z-1) cost+=price.at(countr_zero(z));
            if (cost>=limit) return;
            if (m&1) {
                check(price.size()<64,"odd type capacity");
                Mask key=Mask(1)<<price.size();
                price.push_back(w);
                required |= key;
                if (h==star) { check(w==10,"star weight"); star_bit=key; }
            }
            layer[m][h]={0u,w,required};
            check((w%15!=0)==(h==star),"modulo 15");
            if (!cost) {
                ++zero[m];
                divisor[m]=gcd(divisor[m],w);
                check(!(m&1) && (m-10)*w%50400==0,"zero-cost contribution");
            } else {
                ++positive[m];
                check(m==9 || m==10 || m==11 || (m==12 && (required&star_bit)),
                      "positive-cost layers");
            }
        };
        if (m==9) for (auto [code,t] : trees) offer(t);
        else for (auto [g,t] : layer[m-1]) for (int i=0; i<45; ++i)
            if (!(g>>i&1)) offer(g|(Mask(1)<<i));
    }
    check(star_bit && price.size()==10,"star and odd types");
    check(zero==map<int,int>{{10,4},{12,362},{14,34}},"zero-cost counts");
    check(divisor==map<int,int>{{10,25200},{12,25200},{14,75600}},"weight gcds");
    check(positive==map<int,int>{{9,7},{10,12},{11,3},{12,1}},"positive-cost counts");
    for (auto [m,c] : zero) cout<<"Zero cost, edges/count/gcd: "<<m<<' '<<c<<' '<<divisor[m]<<'\n';
    for (auto [m,c] : positive) cout<<"Positive cost, edges/count: "<<m<<' '<<c<<'\n';
}

int main() {
    initialize();
    Sum bound=baseline();
    extensions();
    check(bound==933231600,"distance");
    cout<<"Distance lower bound: "<<bound<<"\nPASS\n";
}
