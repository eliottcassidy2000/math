// Universal gain 2 would survive every linear combination of word probes
// whose coefficients sum to one. Test one such necessary condition mod 2^64.
// No probabilistic inference. A match would require further tests.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>
using namespace std;

using U = uint64_t;
using Board = array<int,8>;
using Column = array<U,24>;

// Ordinary vertices are numbered 0 to n-1.
Board canonical(Board a, int n) {
    // Only permutations within each outdegree class need be tried.
    array<int,8> perm{};
    iota(perm.begin(),perm.end(),0);
    auto degree = [&](int i){ return __builtin_popcount(a[i]); };
    auto order = [&](int i,int j){
        return make_pair(degree(i),i) < make_pair(degree(j),j);
    };
    sort(perm.begin(),perm.begin()+n,order);
    Board best{};
    while (true) {
        Board b{};
        for (int i=0;i<n;i++)
            for (int j=0;j<n;j++)
                b[i] |= ((a[perm[i]]>>perm[j])&1)<<j;
        best = max(best,b);
        int i = 0;
        while (i<n) {
            int j=i+1;
            while (j<n && degree(perm[j])==degree(perm[i])) j++;
            if (next_permutation(perm.begin()+i,perm.begin()+j)) break;
            i=j;
        }
        if (i==n) return best;
    }
}

int height(const Board& a,int n) {
    if (!n) return 1;
    int dp[256][8]{};
    for (int s=1;s<1<<n;s++)
        for (int i=0;i<n;i++) if (s>>i&1) {
            int r=s^(1<<i);
            if (!r) dp[s][i]=1;
            for (int v=r&~a[i];v;v&=v-1)
                dp[s][i]+=dp[r][__builtin_ctz(v)];
        }
    auto row = dp[(1<<n)-1];
    return accumulate(row,row+n,0);
}

Column step(Column w,int c) {
    Column r{};
    for (int base : {0,12}) {
        int a=c>>1,b=c&1;
        for (int i=0;i<12;i++) {
            U v=w[base+6*a+i%6];
            if (i%6>=2 || a) v+=w[base+i/6*6+2*(b+1)+i%2];
            if (i%2 || b) v+=w[base+(i|1)];
            r[base+i]=v;
        }
        c=a+2*b;
    }
    return r;
}

Column probes(int guard,int order) {
    // Exactly the same coefficients and words for both apex directions.
    Column e{};
    for (int k : {2,3,14,15,12*order,12*order+1}) e[k]=1;
    Column d=e;
    mt19937_64 gen(519);
    for (int i=0;i<48;i++) {
        Column f=e;
        int len=1+i%8;
        while (len--) f=step(f,gen()%4);
        U z=gen();
        for (int j=0;j<24;j++) d[j]+=z*(f[j]-e[j]);
    }
    return step(d,guard);
}

// For each path triple, endpoints i,j,k,l use one-based indices, 0 if absent.
// Expand its value as a polynomial in apex wins, merging repeated bits.
void add(U *z, const Column& w, int n, int i, int j, int k, int l, int ways) {
    auto bit=[](int a){return a ? 1<<(a-1) : 0;};
    for (int t=0;t<2;t++) {
        int e=12*t+(j?2:0)+bool(l);
        for (int a=0;a<=bool(i);a++) for (int b=0;b<=bool(k);b++) {
            int x=bit(j)|a*bit(i), y=bit(l)|b*bit(k);
            int m=t ? y+(x<<n) : x+(y<<n);
            U value=w[e+6*a+2*b]-(a?w[e+2*b]:0)
                    -(b?w[e+6*a]:0)+(a&&b?w[e]:0);
            z[m]+=value*ways;
        }
    }
}

void outputs(const Board& a,int n,const array<Column,2>& w,vector<U>& out) {
    // For each permutation, both cuts must include all backward adjacencies.
    int hist[9][9][9][9]{};
    int p[8];
    iota(p,p+n,0);
    do {
        int bad[3],d=0;
        for (int i=1;i<n;i++) if (!(a[p[i-1]]>>p[i]&1)) {
            bad[d++]=i;
            if (d==3) break;
        }
        auto record=[&](int i,int j) {
            hist[i?p[i-1]+1:0][i<j?p[i]+1:0][i<j?p[j-1]+1:0][j<n?p[j]+1:0]++;
        };
        if (d==2) record(bad[0],bad[1]);
        if (d==1) {
            for (int i=0;i<=bad[0];i++) record(i,bad[0]);
            for (int j=bad[0]+1;j<=n;j++) record(bad[0],j);
        }
        if (d==0) for (int i=0;i<=n;i++) for (int j=i;j<=n;j++) record(i,j);
    } while (next_permutation(p,p+n));
    int M=1<<(2*n);
    for (auto &v : w) {
        size_t start=out.size();
        out.resize(start+M);
        U *z=out.data()+start;
        for (int i=0;i<=n;i++) for (int j=0;j<=n;j++)
            for (int k=0;k<=n;k++) for (int l=0;l<=n;l++) {
                int s=hist[i][j][k][l];
                if (s) add(z,v,n,i,j,k,l,s);
            }
        // Subset zeta transform evaluates every assignment to the 2n bits.
        for (int k=1;k<M;k*=2)
            for (int i=0;i<M;i+=2*k)
                for (int j=i;j<i+k;j++) z[j+k]+=z[j];
    }
}

int main(int argc,char **argv) {
    int guard=argc>1?stoi(argv[1]):0;
    assert(0<=guard && guard<=3);
    array<Column,2> w={probes(guard,0),probes(guard,1)};
    map<int,vector<pair<int,Board>>> groups;
    set<Board> reps{Board{}};
    int expected[]={1,1,1,2,4,12,56,456,6880};
    for (int n=0;n<=8;n++) {
        assert(int(reps.size())==expected[n]);
        set<Board> next;
        for (auto &a : reps) {
            groups[height(a,n)].emplace_back(n,a);
            if (n==8) continue;
            for (int r=0;r<1<<n;r++) {
                Board b=a;
                b[n]=r;
                for (int i=0;i<n;i++) if (!(r>>i&1)) b[i]|=1<<n;
                next.insert(canonical(b,n+1));
            }
        }
        reps.swap(next);
    }
    uint64_t count=0;
    for (auto &group : groups) {
        vector<U> out;
        for (auto &[n,a] : group.second) outputs(a,n,w,out);
        count+=out.size();
        sort(out.begin(),out.end());
        // Check all possible differences of two, including wraparound.
        size_t j=0;
        for (U x : out) {
            if (x+2<x) {
                if (binary_search(out.begin(),out.end(),x+2)) return 1;
            } else {
                while (j<out.size() && out[j]<x+2) j++;
                if (j<out.size() && out[j]==x+2) return 1;
            }
        }
    }
    cout<<"Guard "<<guard<<", "<<count<<" marked representatives, no gain two\n";
}
