/* Connected spanning subgraphs of ten-vertex hosts, modulo S_10.
   C11, one thread. Input: hexadecimal 45-bit masks.
   Default: print edge count, number of types, number of labelled graphs.
   "tags": first 16 hosts form B16. For each connected odd-edge type outside
   B16 print the union of its other host labels and its labelled multiplicity. */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint16_t Set;
typedef uint64_t Mask;
enum { N = 10, FULL = 1023, CAP = 85000, BUCKETS = 1 << 18 };

typedef struct {
    Mask edges, source;
    Set adj[N];
    uint32_t color[N];
    int next;
} Graph;

typedef struct {
    Graph list[CAP];             /* 1-based, with 0 denoting a null link */
    int head[BUCKETS], count;
} Layer;

static Layer first, second;
static int left[45], right[45];

static void require(int ok, const char *reason) {
    if (!ok) {
        fprintf(stderr, "enumeration failed: %s\n", reason);
        exit(2);
    }
}

static unsigned size(Set s) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount((unsigned)s);
#else
    unsigned k = 0;
    for (; s; s &= s-1) ++k;
    return k;
#endif
}

static unsigned low(Mask s) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(s);
#else
    unsigned k = 0;
    while (!(s & 1)) { ++k; s >>= 1; }
    return k;
#endif
}

static int connected(const Graph *g) {
    Set seen = 1, todo = 1;
    while (todo) {
        unsigned i = low(todo);
        todo &= todo - 1;
        todo |= g->adj[i] & ~seen;
        seen |= g->adj[i];
    }
    return seen == FULL;
}

/* Both the bucket and each color are invariant under relabeling.
   Collisions only cause extra bijection tests. */
static unsigned bucket(Graph *g) {
    uint32_t hash = 0, degree[N];
    for (int i = 0; i < N; ++i) degree[i] = size(g->adj[i]);
    for (int i = 0; i < N; ++i) {
        uint32_t c = degree[i];
        for (Set r = g->adj[i]; r; r &= r-1)
            c += UINT32_C(1) << (3 * degree[low(r)]);
        g->color[i] = c;
        c ^= c >> 16; c *= UINT32_C(0x7feb352d);
        c ^= c >> 15; c *= UINT32_C(0x846ca68b);
        hash += c ^ (c >> 16);
    }
    return hash & (BUCKETS-1);
}

/* Exact isomorphism. Keep all completions for automorphism orders, or
   return at the first completion for existence. At most 10! completions. */
static uint32_t search(const Graph *a, const Graph *b, Set rest,
                       const Set *choices, int all) {
    if (!rest) return 1;
    unsigned i = low(rest), best = size(choices[i]);
    for (Set s = rest; s && best > 1; s &= s-1) {
        unsigned j = low(s), k = size(choices[j]);
        if (k < best) { i = j; best = k; }
    }
    rest ^= 1u << i;
    uint32_t result = 0;
    for (Set p = choices[i]; p; p &= p-1) {
        unsigned j = low(p);
        Set updated[N];
        int ok = 1;
        for (Set q = rest; q; q &= q-1) {
            unsigned k = low(q);
            Set available = choices[k] & ~(1u << j);
            updated[k] = available & ((a->adj[i] >> k & 1)
                                      ? b->adj[j] : ~b->adj[j]);
            if (!updated[k]) { ok = 0; break; }
        }
        if (ok) {
            result += search(a, b, rest, updated, all);
            if (result && !all) break;
        }
    }
    return result;
}

static uint32_t bijections(const Graph *a, const Graph *b, int all) {
    Set choices[N] = {0};
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j)
            if (a->color[i] == b->color[j]) choices[i] |= 1u << j;
        if (!choices[i]) return 0;
    }
    return search(a, b, FULL, choices, all);
}

static void insert(Layer *layer, Graph *g) {
    if (!connected(g)) return;
    unsigned slot = bucket(g);
    for (int j = layer->head[slot]; j; j = layer->list[j].next) {
        Graph *old = layer->list + j;
        if (old->edges == g->edges || bijections(g, old, 0)) {
            old->source |= g->source;
            return;
        }
    }
    int i = ++layer->count;
    require(i < CAP, "layer bound");
    g->next = layer->head[slot];
    layer->list[i] = *g;
    layer->head[slot] = i;
}

static void start(Layer *layer, Mask edges, Mask label) {
    Graph g = {0};
    g.edges = edges;
    g.source = label;
    for (Mask r = edges; r; r &= r-1) {
        unsigned k = low(r);
        g.adj[left[k]] |= 1u << right[k];
        g.adj[right[k]] |= 1u << left[k];
    }
    insert(layer, &g);
}

static void children(const Graph *g, Layer *next) {
    for (Mask r = g->edges; r; r &= r-1) {
        unsigned k = low(r);
        Graph child = *g;
        child.edges ^= UINT64_C(1) << k;
        child.adj[left[k]] ^= 1u << right[k];
        child.adj[right[k]] ^= 1u << left[k];
        insert(next, &child);
    }
}

int main(int argc, char **argv) {
    int tags = argc == 2 && !strcmp(argv[1], "tags");
    require(argc == 1 || tags, "mode");
    for (int i = 0, k = 0; i < N; ++i)
        for (int j = i+1; j < N; ++j, ++k) { left[k] = i; right[k] = j; }

    Mask hosts[80];
    int sizes[80] = {0}, n = 0;
    while (n < 80 && scanf("%" SCNx64, &hosts[n]) == 1) {
        require(!(hosts[n] >> 45), "edge mask");
        for (Mask r = hosts[n]; r; r &= r-1) ++sizes[n];
        ++n;
    }
    require(feof(stdin) && n > 0 && n < 80 && (!tags || n > 16), "host list");

    Layer *current = &first, *next = &second;
    int total = 0;
    for (int m = 45; m >= 9; --m) {
        /* The low bit records membership in the original sample. Every
           candidate gets its own bit even for isomorphic hosts. */
        for (int i = 0; i < n; ++i)
            if (sizes[i] == m)
                start(current, hosts[i], tags && i >= 16 ? UINT64_C(1) << (i-15) : 1);
        if (!current->count) continue;
        total += current->count;
        require(total < 250000, "total type bound");
        Mask weight = 0;
        for (int j = 1; j <= current->count; ++j) {
            const Graph *g = current->list + j;
            uint32_t aut = bijections(g, g, 1);
            require(aut > 0 && 3628800 % aut == 0, "automorphism order");
            Mask w = 3628800 / aut;
            weight += w;
            if (tags && (m & 1) && !(g->source & 1))
                printf("%016" PRIx64 " %" PRIu64 "\n", g->source >> 1, w);
            if (m > 9) children(g, next);
        }
        if (!tags) printf("%d %d %" PRIu64 "\n", m, current->count, weight);
        memset(current->head, 0, sizeof current->head);
        current->count = 0;
        Layer *tmp = current;
        current = next;
        next = tmp;
    }
    return 0;
}

