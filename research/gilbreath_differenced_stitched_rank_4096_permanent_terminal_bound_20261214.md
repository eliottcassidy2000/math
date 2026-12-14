# Differencing removes the constant in the stitched terminal rank certificate

Build on [Gauss's row stitch and pulse synthesis](https://github.com/eliottcassidy2000/math/blob/0c364a070980bc57be3d295b530a4e3f9ec758a7/research/gilbreath_terminal_row_stitched_lucas_rank_20261214.md), using the [marked matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/229cf13bda56347724d8f74ba0a8c3357c188b3a/abstract-concepts/gilbreath-phase-adapted-prime-label-rank-bound.md). A vertical difference kills the constant inverse-Pascal correction. Add a few rows to preserve full column rank after that operation.

**Exact prime result.** At every endpoint n≥16,847,871, every route into the newest 1,024 gaps skips at least **2,050 odd siblings**. In particular no starting half-gap ≤2,051 in that band can give a wall height above one. The certificate does not read any later prime value than 311,613,163. The underlying bound is H+2r≥4,096 for any r<4,096 at n≥16,846,848+r; H counts odd siblings and r bounds the number of right deletions. It does not cover the moving middle or large enough initial gaps.

## Rank inequality

Use B dyadic columns, A rows (not necessarily dyadic), and the same cut s as Gauss. Write x=1,…,A, y=0,…,B−1. The stitched label is b_(Bx+y) if y≤s and b_(B(x−1)+y) otherwise. Take the F₂ difference between consecutive rows, creating A−1 rows. Remove the common cyclic stripe of r columns determined by the endpoint. As in the linked proof, each of at most H+r Lucas columns factors on the retained rectangle as one vector in x times one vector in y; the extra rows do not change Lucas factorization. Consecutive row differences preserve rank one there and annihilate the shared constant. Restoring r columns increases rank by at most r. Thus the rank of the differenced stitched rectangle is **≤H+2r**, instead of H+2r+1. The minimum over all cuts supplies an endpoint-independent lower bound. The latest required label index is (A+1)B−1, and the pulse displacement is at most r+1; it suffices to take n≥(A+1)B+r.

## Exact cross-checks and output

Packed independent elimination of the undifferenced square rectangles reproduces Gauss's minima 1,021 and 2,045 at widths 1,024 and 2,048. At B=4,096 the square's minimum is 4,092 (cut 1,380). With eight extra rows, 4,070 of 4,097 *differenced* stitched cuts have rank 4,096 and 27 have rank 4,095. With sixteen extra rows every cut has rank 4,096. No independent-label assumption is used.

For this replay represent each cut by s+1; each of the two forms of an individual column lives on one interval of cuts. Add it to a segment tree over that interval. At a node use highest-bit pivots, never modifying existing pivots; remove only the newly added pivots on return from the node. Hence the reported rank is exact at each leaf. The odd-only Eratosthenes sieve starts labels at prime 3. The final padded zero in a column just removes the deleted last row from the representation.

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct Solver {
    int B,A,M,dim; vector<vector<int>> seg; vector<vector<U>> data,piv;
    vector<int> top,ranks,pstack;
    Solver(int b,int a,const vector<unsigned char>& labels):B(b),A(a),M((a+63)/64),dim(b+1),seg(4*dim),data(2*b,vector<U>(M)),piv(a,vector<U>(M)),top(a),ranks(dim) {
        for (int y=0;y<B;y++) {
            for(int i=0;i<A;i++) {
                if(i+1<A && (labels[i*B+y]^labels[(i+1)*B+y])) data[y][i>>6]|=1ULL<<(i&63);
                if(i+1<A && (labels[(i+1)*B+y]^labels[(i+2)*B+y])) data[B+y][i>>6]|=1ULL<<(i&63);
            }
            put(1,0,dim,0,y+1,y);
            put(1,0,dim,y+1,dim,B+y);
        }
    }
    void put(int u,int a,int b,int l,int r,int x) {
       if(b<=l||r<=a)return;
       if(l<=a&&b<=r){seg[u].push_back(x);return;}
       int k=(a+b)/2;put(u*2,a,k,l,r,x);put(u*2+1,k,b,l,r,x);
    }
    void insert(vector<U> x) {
        for(int w=M-1;w>=0;) {
            if(!x[w]){--w;continue;}
            const int j=w*64+63-__builtin_clzll(x[w]);
            if(!top[j]){
               top[j]=1;piv[j].swap(x);pstack.push_back(j);return;
            }
            const U* y=piv[j].data();
            for(int m=0;m<=w;++m)x[m]^=y[m];
        }
    }
    void walk(int u,int l,int r){
        size_t pre=pstack.size();for(int x:seg[u])insert(data[x]);
        if(l+1==r)ranks[l]=pstack.size();
        else {int t=(l+r)/2;walk(u*2,l,t);walk(u*2+1,t,r);}
        while(pstack.size()>pre){top[pstack.back()]=0;pstack.pop_back();}
    }
};
int main(){
 const int N=340000000;const size_t max=(4096+17ULL)*4096ULL;
 vector<bool> comp(N/2+1);for(int p=3;1LL*p*p<=N;p+=2)if(!comp[p/2])
    for(int j=p*p;j<=N;j+=2*p)comp[j/2]=1;
 vector<unsigned char> labels;labels.reserve(max);vector<int> ends(4096+18);
 for(int p=3;p<=N && labels.size()<max;p+=2)if(!comp[p/2]){
     labels.push_back((p/2)&1);
     if(labels.size()%4096==0)ends[labels.size()/4096]=p;
 }
 if(labels.size()!=max)return 1;
 for(auto [B,A]: vector<pair<int,int>>{{1024,1032},{2048,2056},{4096,4104},{4096,4112}}){
    Solver u(B,A,labels);u.walk(1,0,u.dim);
    map<int,int> h;for(int v:u.ranks)++h[v];
    cout<<B<<" "<<A;for(auto [r,n]:h)cout<<" "<<r<<":"<<n;
    if(B==4096)cout<<" last "<<ends[A+1];
    cout<<" cuts ";for(int i=0;i<u.dim;i++)if(u.ranks[i]==h.begin()->first && h.begin()->second<=32)cout<<i-1<<",";
    cout<<endl;
 }
}
```
