/* B33 connected layers and incidences with all nine marks of size <= 3.
   Reuse the exact graph, bijection and layer routines of ordinary.c.
   Give its standalone entry point a different name in this translation unit. */
#define main ordinary_entry_point
#include "ordinary.c"
#undef main

static int choose2(int n) { return n * (n-1) / 2; }
static int choose3(int n) { return n * (n-1) * (n-2) / 6; }

/* Resolve membership of additions and their one-edge deletions while the
   relevant B33 layer is live. Disconnected graphs belong by the cut tests. */
static int present(const Layer *layer, Mask edges) {
    Graph q = {0};
    q.edges = edges;
    for (Mask r = edges; r; r &= r-1) {
        unsigned k = low(r);
        q.adj[left[k]] |= 1u << right[k];
        q.adj[right[k]] |= 1u << left[k];
    }
    if (!connected(&q)) return 1;
    for (int i = layer->head[bucket(&q)]; i; i = layer->list[i].next) {
        const Graph *candidate = layer->list + i;
        if (edges == candidate->edges || bijections(&q, candidate, 0)) return 1;
    }
    return 0;
}

static void incidences(const Graph *g, int m, Mask totals[9]) {
    uint32_t aut = bijections(g, g, 1);
    require(aut && 3628800 % aut == 0, "automorphism order");
    Mask weight = 3628800 / aut;
    int degree[N], adjacent = 0, triangle = 0, star = 0, path = 0, mixed = 0;
    for (int i = 0; i < N; ++i) {
        degree[i] = (int)size(g->adj[i]);
        adjacent += choose2(degree[i]);
        star += choose3(degree[i]);
    }
    for (Mask r = g->edges; r; r &= r-1) {
        unsigned k = low(r);
        int i = left[k], j = right[k];
        int common = (int)size(g->adj[i] & g->adj[j]);
        triangle += common;
        /* Use ij as the middle edge of a path, with distinct endpoints. */
        path += (degree[i] - 1) * (degree[j] - 1) - common;
    }
    require(triangle % 3 == 0, "triangle count");
    triangle /= 3;
    /* An adjacent pair centered at i and an edge outside its three vertices. */
    for (int i = 0; i < N; ++i) {
        for (Set a = g->adj[i]; a; a &= a-1) {
            for (Set b = a & (a-1); b; b &= b-1) {
                unsigned j = low(a), k = low(b);
                mixed += m - degree[i] - degree[j] - degree[k]
                         + 2 + ((g->adj[j] >> k) & 1);
            }
        }
    }
    int counts[9] = {1, m, adjacent, choose2(m) - adjacent, triangle, star, path,
                     mixed, choose3(m) - triangle - star - path - mixed};
    for (int j = 0; j < 9; ++j) {
        require(counts[j] >= 0, "negative incidence count");
        totals[j] += weight * counts[j];
    }
}

int main(void) {
    for (int i = 0, k = 0; i < N; ++i)
        for (int j = i+1; j < N; ++j, ++k) { left[k] = i; right[k] = j; }
    Mask hosts[33];
    int sizes[33] = {0};
    for (int i = 0; i < 33; ++i) {
        require(scanf("%" SCNx64, &hosts[i]) == 1 && !(hosts[i] >> 45), "B33 host");
        for (Mask r = hosts[i]; r; r &= r-1) ++sizes[i];
    }
    static Mask queries[50000];
    static int sizes_q[50000];
    int n;
    require(scanf("%d", &n) == 1 && n >= 0 && n <= 50000, "query list");
    for (int i = 0; i < n; ++i) {
        require(scanf("%" SCNx64, &queries[i]) == 1 && !(queries[i] >> 45), "query");
        for (Mask r = queries[i]; r; r &= r-1) ++sizes_q[i];
        require(sizes_q[i] >= 11 && sizes_q[i] <= 16, "query layer");
    }
    Layer *current = &first, *next = &second;
    int total = 0;
    for (int m = 45; m >= 9; --m) {
        for (int i = 0; i < 33; ++i)
            if (sizes[i] == m) start(current, hosts[i], 1);
        for (int i = 0; i < n; ++i)
            if (sizes_q[i] == m) printf("q %d %d\n", i, present(current, queries[i]));
        if (!current->count) continue;
        total += current->count;
        require(total < 250000, "total type bound");
        Mask totals[9] = {0};
        for (int j = 1; j <= current->count; ++j) {
            const Graph *g = current->list + j;
            incidences(g, m, totals);
            if (m > 9) children(g, next);
        }
        printf("%d %d", m, current->count);
        for (int j = 0; j < 9; ++j) printf(" %" PRIu64, totals[j]);
        puts("");
        memset(current->head, 0, sizeof current->head);
        current->count = 0;
        Layer *tmp = current;
        current = next;
        next = tmp;
    }
    return 0;
}

