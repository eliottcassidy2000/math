// Input from check_gewirtz.py. All labels are zero-based.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using Word = uint64_t;
using Perm = std::array<unsigned char,56>;
constexpr int N=3400, D=7812, W=(N+63)/64, H=(D+63)/64;
using Bank = std::array<Word,H>;
struct Set {
    Word b[W];
    void add(int x) { b[x/64]|=Word(1)<<(x%64); }
    void remove(int x) { b[x/64]&=~(Word(1)<<(x%64)); }
};
Perm A[N], B[D];
unsigned char edge[N][N];
Set graph[N];                    // same-bank graph restricted to this orbit case
Bank opposite[N], possible[40];  // surviving opposite candidates at each depth
int local[N], orderAt[40][N], colorAt[40][N];
int chunks, goal, other;
uint64_t nodes, pruned;
void check(bool ok) { if (!ok) { puts("FAILED"); std::exit(1); } }
bool compatible(const Perm& g,const Perm& h) {
    for (int i=0;i<56;i++) if (g[i]==h[i]) return false;
    return true;
}

// At depth d we have picked identity, seed, orbit representative and d more.
// Greedy independent color classes bound a clique in every prefix of the order.
void search(Set& cand,int d) {
    ++nodes;
    Set Q=cand;
    int end=0,ncolors=0,lo=0;
    while (true) {
        while (lo<chunks && !Q.b[lo]) ++lo;
        if (lo>=chunks) break;
        ++ncolors;
        Set C=Q;
        int j=lo;
        while (true) {
            while (j<chunks && !C.b[j]) ++j;
            if (j==chunks) break;
            int x=64*j+__builtin_ctzll(C.b[j]);
            Q.remove(x);
            C.remove(x);
            orderAt[d][end]=x;
            colorAt[d][end++]=ncolors;
            for (int k=j;k<chunks;k++) C.b[k]&=~graph[x].b[k];
        }
    }
    // In reverse order, stop when even all remaining colors cannot suffice.
    for (int i=end-1;i>=0;i--) {
        if (colorAt[d][i]+d<goal) return;
        int x=orderAt[d][i];
        cand.remove(x);
        if (other) {
            int left=0;
            for (int a=0;a<H;a++) {
                Word y=possible[d][a]&opposite[local[x]][a];
                possible[d+1][a]=y;
                left+=__builtin_popcountll(y);
            }
            if (left<other) { ++pruned; continue; }
        }
        check(d+1<goal);  // a complete witness would refute the bound
        Set next{};
        Word live=0;
        for (int j=0;j<chunks;j++) {
            next.b[j]=cand.b[j]&graph[x].b[j];
            live|=next.b[j];
        }
        if (live) search(next,d+1);
    }
}

int main() {
    uint32_t orbit[N];
    static_assert(sizeof(Perm)==56);
    check(fread(A,56,N,stdin)==N && fread(B,56,D,stdin)==D);
    check(fread(orbit,sizeof(uint32_t),N,stdin)==N);
    for (int i=0;i<N;i++) {
        check(orbit[i]<=uint32_t(i) && orbit[orbit[i]]==orbit[i]);
        for (int j=0;j<N;j++) edge[i][j]=compatible(A[i],A[j]);
        for (int j=0;j<D;j++) if (compatible(A[i],B[j]))
            opposite[i][j/64]|=Word(1)<<(j%64);
    }
    for (int test=0;test<2;test++) {
        goal=(test?28:37)-3;
        other=test?20:0;
        nodes=pruned=0;
        for (int x=0;x<N;x++) if (orbit[x]==uint32_t(x)) {
            // x represents the first occupied orbit. Later vertices may
            // share this orbit but cannot belong to an earlier orbit.
            int n=0;
            for (int i=0;i<N;i++) if (orbit[i]>=uint32_t(x) && edge[x][i]) local[n++]=i;
            chunks=(n+63)/64;
            Set P{};
            possible[0]=opposite[x];
            for (int i=0;i<n;i++) {
                graph[i]=Set{};
                P.add(i);
                for(int j=0;j<n;j++) if (edge[local[i]][local[j]]) graph[i].add(j);
            }
            search(P,0);
        }
        printf("Excluded %d compatible same-bank maps with >=%d common opposite choices. "
               "Nodes %llu, opposite-size prunes %llu.\n",goal+3,other,
               (unsigned long long)nodes,(unsigned long long)pruned);
        fflush(stdout);
    }
}
