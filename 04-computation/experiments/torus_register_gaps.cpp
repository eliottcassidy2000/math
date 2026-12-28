// Enumerate strong tournament classes with H <= 763 by inserting a new vertex.
// Canonicalize by outdegree, then color refinement, then all remaining ties.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <vector>
using namespace std;
constexpr int N = 14, CAP = 763;
using Board = array<int,N>;
int first(int s) { return __builtin_ctz(s); }

Board canonical(const Board& t, int n) {
    Board p{}, colors{}, sizes{};
    for (int i=0; i<n; i++) p[i] = i;
    int count=1;
    for (;;) {
        array<Board,N> key{};
        for (int i=0; i<n; i++) {
            key[i][0] = colors[i];
            for (int s=t[i]; s; s&=s-1) key[i][1+colors[first(s)]]++;
        }
        sort(p.begin(),p.begin()+n,[&](int a,int b){return key[a]<key[b];});
        int c=0;
        for (int i=0; i<n; i++) {
            if (i && key[p[i-1]]!=key[p[i]]) ++c;
            colors[p[i]]=c;
        }
        if (count==c+1 || c+1==n) break;
        count=c+1;
    }
    for (int i=0; i<n; i++) sizes[colors[i]]++;
    for (int i=0; i<n; i+=sizes[colors[p[i]]])
        sort(p.begin()+i,p.begin()+i+sizes[colors[p[i]]]);
    Board best{};
    for (;;) {
        Board rows{};
        for (int i=0; i<n; i++) {
            int y=t[p[i]], b=0;
            for (int j=0; j<n; j++) b|=((y>>p[j])&1)<<j;
            rows[i]=b;
            if (b!=best[i]) {
                if (b>best[i]) {
                    for (int k=i+1; k<n; k++)
                        for (int j=0; j<n; j++) rows[k]|=((t[p[k]]>>p[j])&1)<<j;
                    best=rows;
                }
                break;
            }
        }
        int i=0;
        while (i<n) {
            int j=i+sizes[colors[p[i]]];
            if (next_permutation(p.begin()+i,p.begin()+j)) break;
            i=j;
        }
        if (i==n) return best;
    }
}

int startp[1<<N][N], endp[1<<N][N], h[1<<N];
void visit(const Board& t, int n, set<Board>& children) {
    const int m=(1<<n)-1;
    for (int s=1; s<=m; s++) {
        for (int u=s; u; u&=u-1) {
            int i=first(u), r=s^(1<<i);
            int a=!r,b=!r;
            for (int v=r&t[i];v;v&=v-1) a+=startp[r][first(v)];
            for (int v=r&~t[i];v;v&=v-1) b+=endp[r][first(v)];
            startp[s][i]=a; endp[s][i]=b;
        }
    }
    int c[N][N]={};
    for (int s=1; s<m; s++)
        for (int u=s; u; u&=u-1)
            for (int v=m^s; v; v&=v-1)
                c[first(u)][first(v)]+=endp[s][first(u)]*startp[m^s][first(v)];
    h[0]=0;
    for (int i=0; i<n; i++) h[0]+=startp[m][i];
    if (h[0]>CAP) abort();
    if (h[0]==3 || h[0]==9 || h[0]==27 || h[0]==63 || h[0]==109 ||
        h[0]==189 || h[0]==763) {
        printf("%d",h[0]);
        for (int i=0; i<n; i++) printf(" %d",t[i]);
        printf("\n");
    }
    for (int y=1; y<m; y++) {
        int i=first(y), z=y&(y-1), x=h[z]+startp[m][i]-endp[m][i];
        for (int v=m^y; v; v&=v-1) x+=c[first(v)][i];
        for (int v=z; v; v&=v-1) x-=c[i][first(v)];
        h[y]=x;
        if (x>CAP) continue;
        Board child=t;
        for (int j=0; j<n; j++) if (!(y>>j&1)) child[j]|=1<<n;
        child[n]=y;
        children.insert(canonical(child,n+1));
    }
}

int main() {
    set<Board> layer={{2,4,1}}, children;
    for (int n=3; !layer.empty(); n++) {
        if (n>=N) abort();
        fprintf(stderr,"%d %zu\n",n,layer.size());
        for (auto& t:layer) visit(t,n,children);
        layer.swap(children);
        children.clear();
    }
}
