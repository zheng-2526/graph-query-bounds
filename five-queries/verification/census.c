/* Exact incidence counts and embedding counts on ten labeled vertices. */
#include "graphs.h"

enum { LIMIT=5, TMAX=50, HBASE=33, HMAX=1835 };
static int kchoose[46][LIMIT+1], ntypes;
static Mask generators[9][45], representative[TMAX], hosts[HMAX];
static int multiplicity[TMAX], sz[HMAX], arity[TMAX];
static uint16_t *lookup[LIMIT+1];
static int64_t plus[TMAX],swaps[TMAX];

/* The j-element subsets of [0,45) in colexicographic order. */
static int rank_in_size(Mask g) {
    int index=0, step=0;
    for (;g;g &= g-1) index += kchoose[low(g)][++step];
    return index;
}

/* Adjacent vertex transpositions generate the full permutation group.
   A mark gets its type number as soon as it enters the queue. */
static void place(int j, Mask g, Mask *queue) {
    int idx = rank_in_size(g);
    if (lookup[j][idx]) return;
    int ty = ++ntypes;
    require(ty < TMAX, "shape count");
    representative[ty]=g;
    arity[ty]=j;
    lookup[j][idx]=ty;
    int n=1;
    queue[0]=g;
    for (int i=0;i<n;++i) {
        for (int t=0;t<9;++t) {
            Mask h=0;
            for (Mask a=queue[i];a;a&=a-1) h |= generators[t][low(a)];
            idx=rank_in_size(h);
            if (!lookup[j][idx]) {
                lookup[j][idx]=ty;
                require(n < kchoose[45][j], "orbit capacity");
                queue[n++]=h;
            } else require(lookup[j][idx]==ty, "orbit collision");
        }
    }
    multiplicity[ty]=n;
}

static void setup(void) {
    int id[10][10]={0};
    for(int a=0,i=0;a<10;++a)
        for(int b=a+1;b<10;++b,++i) {
            left[i]=a; right[i]=b; id[a][b]=id[b][a]=i;
        }
    for(int t=0;t<9;++t) {
        int p[10]={0,1,2,3,4,5,6,7,8,9};
        p[t]=t+1; p[t+1]=t;
        for(int e=0;e<45;++e) generators[t][e]=UINT64_C(1)<<id[p[left[e]]][p[right[e]]];
    }
    for(int i=0;i<=45;++i) {
        kchoose[i][0]=1;
        for(int j=1;j<=LIMIT && j<=i;++j)
            kchoose[i][j]=kchoose[i-1][j]+kchoose[i-1][j-1];
    }
    Mask *queue=malloc(sizeof(Mask)*kchoose[45][LIMIT]);
    require(queue!=NULL,"BFS queue");
    for(int j=0;j<=LIMIT;++j) {
        lookup[j]=calloc(kchoose[45][j], sizeof(uint16_t));
        require(lookup[j]!=NULL,"shape table");
        if (j==0) place(0,0,queue);
        else {
            /* Every j-edge shape extends some ordered representative at j-1. */
            int old=ntypes;
            for(int t=1;t<=old;++t) if (arity[t]==j-1)
                for(int e=0;e<45;++e) if (!(representative[t]>>e & 1))
                    place(j, representative[t]|(UINT64_C(1)<<e), queue);
        }
        int check=0;
        for(int t=1;t<=ntypes;++t) if(arity[t]==j) check+=multiplicity[t];
        require(check==kchoose[45][j],"incomplete shape census");
    }
    free(queue);
}
static void count_subsets(Mask left_edges, int j, int idx, int64_t weight, int64_t *totals) {
    ++j;
    for (Mask a=left_edges;a;a&=a-1) {
        int id2=idx+kchoose[low(a)][j];
        totals[lookup[j][id2]]+=weight;
        if (j<LIMIT) count_subsets(a&(a-1), j, id2, weight, totals);
    }
}

/* The contribution from disconnected graphs containing the mark.
   If any component is incomplete, an internal edge can be toggled. */
static int disconnected(int t) {
    Mask g=representative[t];
    int c[10]={0,1,2,3,4,5,6,7,8,9};
    for (Mask a=g;a;a &= a-1) {
        int i=low(a), x=c[left[i]], y=c[right[i]];
        for(int j=0;j<10;++j) if(c[j]==y) c[j]=x;
    }
    int r=10, internal=0;
    for(int i=0;i<10;++i) {
        int prior=0;
        for(int j=0;j<i;++j) prior+=c[i]==c[j];
        internal+=prior;
        r-=prior!=0;
    }
    if(internal!=arity[t]) return 0;
    int f=((r+arity[t])&1) ? -1 : 1;
    for(int i=2;i<r;++i) f*=i;
    return f;
}

static void add_graph(const Graph *g, int m) {
    uint32_t aut=bijections(g,g,1);
    require(aut && 3628800%aut==0,"automorphism order");
    int64_t w=((m&1)?-INT64_C(3628800):INT64_C(3628800))/aut;
    plus[1]+=w;
    count_subsets(g->edges,0,0,w,plus);
}

static void census(void) {
    Layer *cur=&first,*nxt=&second;
    int n0=0,n1=0;
    for(int m=45;m>=9;--m) {
        for(int j=0;j<HBASE;++j)
            if(sz[j]==m) start(cur,hosts[j],1);
        n0+=cur->count;
        require(n0<=250000,"connected type capacity");
        for(int j=1;j<=cur->count;++j) {
            const Graph *g=cur->list+j;
            add_graph(g,m);
            if(m>9) children(g,nxt);
        }
        /* B+ includes each listed isomorphism class. Insert it only
           after generating the next layer. A new entry proves both
           connectivity and disjointness from the classes already seen. */
        for(int j=HBASE;j<HMAX;++j) if(sz[j]==m) {
            int before=cur->count;
            start(cur,hosts[j],2);
            require(cur->count==before+1,"disconnected or duplicate addition");
            add_graph(&cur->list[before+1],m);
            ++n1;
        }
        memset(cur->head,0,sizeof cur->head);
        cur->count=0;
        Layer *tmp=cur;
        cur=nxt;
        nxt=tmp;
    }
    require(n0==133429 && n1==1802,"connected class counts");
    printf("connected %d %d\n",n0,n1);
}

enum { PAIRS=143 };
static Graph sample[2*PAIRS];
static int sign[2*PAIRS];
static int factorial[11]={1};

static int load_graph(Graph *g,Mask edges) {
    int m=0;
    *g=(Graph){0};
    g->edges=edges;
    for (Mask a=edges;a;a&=a-1) {
        unsigned k=low(a);
        g->adj[left[k]]|=1u<<right[k];
        g->adj[right[k]]|=1u<<left[k];
        ++m;
    }
    bucket(g);
    return m;
}
/* For a rigid graph each embedding of the ten vertices yields a
   different labeling. Restore all assignments of the isolated vertices. */
static int embed(const Graph *g,const Set *requirements,int *chosen,int k,int n,Set unused) {
    if (k==n) return factorial[10-k];
    Set choices=unused;
    for(Set p=requirements[k];p;p&=p-1) choices &= g->adj[chosen[low(p)]];
    int result=0;
    for(Set p=choices;p;p&=p-1) {
        chosen[k]=low(p);
        result+=embed(g,requirements,chosen,k+1,n,unused^(1u<<chosen[k]));
    }
    return result;
}
/* Place nonisolated vertices first, favoring those with the most
   previously placed neighbors. Only required adjacencies constrain images. */
static int order_mark(Mask h,Set req[10]) {
    Graph mark;
    require(load_graph(&mark,h)<=5,"mark size");
    int v[10],n=0;
    Set taken=0;
    while(n<10) {
        int pos=-1, best=0;
        for(int i=0;i<10;++i) if(!(taken>>i&1)) {
            int score=10*size(mark.adj[i]&taken)+size(mark.adj[i]);
            if(score>best) { best=score;pos=i; }
        }
        if(pos<0) break;
        req[n]=0;
        for(int i=0;i<n;++i) if(mark.adj[pos]>>v[i]&1) req[n]|=1u<<i;
        taken |= 1u<<pos;
        v[n++]=pos;
    }
    return n;
}
static void read_swaps(void) {
    for(int i=1;i<=10;++i) factorial[i]=factorial[i-1]*i;
    int last=0;
    for(int j=0;j<2*PAIRS;++j) {
        Mask g;
        require(scanf("%" SCNx64,&g)==1 && !(g>>45),"swap mask");
        Graph *row=sample+j;
        int m=load_graph(row,g);
        require(m>=17,"edge lower bound");
        if(j%2==0) {
            require(!row->adj[9],"old graph has no isolated vertex at 9");
            last=m;
        } else {
            require(m==last && connected(row),"layer or connectivity");
            int ok=0;
            for(int i=0;i<10;++i) if(size(row->adj[i])>=7) ok=1;
            require(ok,"degree");
        }
        sign[j]=((m&1)?-1:1)*((j&1)?1:-1);
        require(bijections(row,row,1)==1,"nonrigid mask");
        for(int i=0;i<j;++i) require(!bijections(sample+i,row,0),"isomorphic pair");
        /* Count changed incidences as a second check on the direct
           embedding calculation. The class weight 10! is applied later. */
        swaps[1]+=sign[j];
        count_subsets(g,0,0,sign[j],swaps);
    }
    printf("rigid pairs %d\n",PAIRS);
}

static int64_t change(Mask h) {
    Set requirements[10]={0};
    int n=order_mark(h,requirements);
    int64_t out=0;
    for(int j=0;j<2*PAIRS;++j) {
        int chosen[10];
        out+=sign[j]*embed(sample+j,requirements,chosen,0,n,FULL);
    }
    return out;
}

int main(void) {
    setup();
    for(int i=0;i<HMAX;++i) {
        require(scanf("%" SCNx64,hosts+i)==1 && !(hosts[i]>>45),"host");
        for(Mask g=hosts[i];g;g&=g-1) ++sz[i];
    }
    census();
    read_swaps();
    for(int t=1;t<=ntypes;++t) {
        int p=multiplicity[t];
        require(3628800%p==0 && plus[t]%p==0,"incidence divisibility");
        int64_t v=plus[t]/p+disconnected(t);
        int64_t delta=change(representative[t]);
        require(delta==(3628800/p)*swaps[t],"embedding versus incidence count");
        printf("shape %d %012" PRIx64 " %d %d %d %" PRId64 " %" PRId64 " %" PRId64 "\n",
            t,representative[t],p,3628800/p,disconnected(t),v,delta,v+delta);
    }
    Mask g;
    while(scanf("%" SCNx64,&g)==1) {
        int k=0;
        for(Mask a=g;a;a&=a-1) ++k;
        require(k<=LIMIT && !(g>>45),"bad query");
        printf("id %d\n",lookup[k][rank_in_size(g)]);
    }
    require(feof(stdin),"trailing input");
    for(int j=0;j<=LIMIT;++j) free(lookup[j]);
    return 0;
}
