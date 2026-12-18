# Eleven moving fronts attain period 256 at exactly height 108

For the synthetic moving-front recursion, take negative-index entries to be zero and update all entries simultaneously by
```
x_i' = ||x_i−x_(i−1)|−|x_(i−1)−x_(i−2)||.
```
The [width-ten result](./gilbreath-ten-moving-fronts-period128-minimum52.md) and [Hadamard/Peirce width-eleven lower bound through 75](./gilbreath-moving-fronts-fixed-interval-search-period256-lower75.md) extend to a sharp width-eleven result. At cap 107 there is no period-256 cycle. At cap **108** there are exactly **four** phase classes:
```
108,0,0,91,26,16,10,12,0,4,2
108,0,0,94,26,5,20,1,2,17,0
108,108,0,91,43,12,14,25,41,2,0
108,108,0,94,40,7,21,17,33,0,6
```
Width twelve cannot attain 512 at cap 132: its final two layer counts are eight width-eleven maximal prefixes and zero width-twelve completions. These are height and period bounds inside the model, not prime-height estimates.

## Replay and its completeness

Height never increases, so a qualifying eventual period would occur on a periodic state under the original cap. The first two coordinates are fixed; if the first is nonzero the second lies below it, and if the first is zero the second is unrestricted. The prior width-four no-doubling theorem forces width four to attain period two for any of the maximal periods under test, followed by doubling at each step.

For a periodic prefix of period p, the last two coordinate traces determine a nonexpansive scalar p-step return F. Every periodic scalar orbit is an isometry in its finite subset of the line, hence fixed or 2-periodic. G(x)=F²(x)−x is nonincreasing, so binary search finds the first zero. The full zero set is an interval where F is either identity or reflection. If L is its first point and F(L)>L, F(L) is the last point and reflection's smaller addresses are exactly L≤x≤floor((L+F(L))/2), including the fixed center if integral. If F(L)=L and doubling is required, discard the entire interval. Recording just the smaller member of each nontrivial pair removes exactly the phase ambiguity, because one p-step return preserves the marked phase of the prefix.

At cap 107, the maximal-period prefix counts at widths 8–11 are 108826, 2464, 42, 0. At cap 108, they are 117106, 2742, 48, 4. The complete small-code replay below prints all witnesses if given a third argument, otherwise it stops at the first one. Build with `g++ -O3 -std=c++17` and run with arguments `107 11 all`, `108 11 all`, and `132 12 all`.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
int maxv,K,init[16];long long nodes[16]={};bool findone;
bool dfs(int k,int p,const vector<int>&a,const vector<int>&b){
 if(k==K){
   cout<<"found "<<maxv<<" "<<K<<" "<<p<<": ";for(int j=0;j<K;j++)cout<<init[j]<<",";cout<<"\n";return true;
 }
 int want=k+1>=4 ? (1<<(k+1-3)):0;
 vector<int> dev(p);for(int j=0;j<p;j++)dev[j]=abs(a[j]-b[j]);
 const auto F=[&](int y){for(int t=0;t<p;t++)y=abs(abs(y-b[t])-dev[t]);return y;};
 const auto G=[&](int y){return F(F(y))-y;};
 int l=0,r=maxv;while(l<r){int m=(l+r)>>1;if(G(m)>0)l=m+1;else r=m;}
 const int lo=l,olf=F(lo);if(F(olf)!=lo || (want==2*p && olf==lo))return false;
 for(int x=lo;x<=(olf>lo?(lo+olf)/2:maxv);x++){
   int y=olf>lo ? lo+olf-x : F(x);
   if(y<x|| (olf==lo&&F(y)!=x))continue;
   int p2=y==x?p:2*p;if(want&&p2!=want)continue;nodes[k+1]++;
   vector<int> aa(p2),bb(p2);for(int j=0,z=x;j<p2;j++){int t=j%p;aa[j]=b[t];bb[j]=z;z=abs(abs(z-b[t])-dev[t]);}
   init[k]=x;
   if(dfs(k+1,p2,aa,bb)&&findone)return true;
 }
 return false;
}
int main(int argc,char**argv){
 maxv=atoi(argv[1]); K=atoi(argv[2]);findone=argc==3;bool yes=false;
 for(int a=0;a<=maxv;a++)for(int b=0;b<=(a?a:maxv);b++){init[0]=a;init[1]=b;
   if(dfs(2,1,vector<int>{a},vector<int>{b})){yes=true;if(findone)return 0;}
 }
 cout<<"done "<<maxv<<" "<<K<<" counts:";for(int k=3;k<=K;k++)cout<<" "<<nodes[k];cout<<"\n";
}

```
