# Two wrong adjacent comparisons: the sharp Gilbreath parity cut is 342 through 30 million

The [shifted short-tape ladder](https://github.com/eliottcassidy2000/math/blob/4dbc7d1db0c378fdc8bc009c00bc62ea750c8d29/research/cauchy-gilbreath-shifted-short-tape-reserve-ladder.md) gives exact counts, not just the first nonzero lane. The [one-wrong-adjacent-report result](https://github.com/eliottcassidy2000/math/blob/d8d7ee770a15899b552bc67e239d55fdbedfcdf3/research/fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md) gives width 331 through 30,000,000 with 16 erased prime phases. Allow two wrong adjacent comparison reports instead. The sharp width is **342**, using **326 adjacent reports**, for all eligible endpoints through the same cutoff. This is still a parity reserve. It does not show that integer cells discharge the same budget or that future prime gaps obey it.

At width 341 just two endpoints fail: **24,506,359** and **27,801,841**, each requesting 104 odd cells and guaranteed only 103. Both guarantee 104 at width 342. They are also the only tight endpoints at width 342. The worst two faults at those endpoints occur in **different** lanes; looking only for a single damaged interval would certify too much.

## Why the two-lie computation is exact

Use the inherited 16 signed lanes. In one lane of length n, the signed sum is S, and its minority count, after forgetting its phase, is (n−|S|)/2. A single wrong adjacent XOR flips a suffix. Up to global sign we can instead flip a prefix. The exact loss E_1 is the maximum increase in the absolute sum under a prefix flip, divided by two.

Two wrong adjacent XORs in the same lane flip the interval between the wrong comparisons. With zero or one wrong comparison allowed as well, **all** intervals are admissible (including empty, prefixes, and suffixes, up to global flip). Set U and V to the maximum and minimum contiguous signed interval sum. The two-comparison loss E_2 is exactly

    (max(|S−2U|, |S−2V|)−|S|)/2.

Find U,V in one pass by taking max and min differences from the preceding prefix extrema. Across lanes let T_1,T_2 be the largest one-comparison losses in two distinct lanes. The reserve after at most two arbitrary wrong reports is B−max(max_j E_2(j), T_1+T_2). The two terms exhaust all locations of those faults. Reserve is monotone when extending the prefix: any admissible completion of the longer prefix restricts to one for the shorter prefix, and appending a bit cannot lower the minority of its lane. Hence failure at 341 rules out every smaller width. As before the requested number is the running maximum actual half-gap, including the next gap when it is in range, minus one.

At the first witness and widths 341,342, (B, largest E_1, largest E_2, T_1+T_2) is respectively (111,4,5,8) and (112,4,6,8). At the second it is (112,5,7,9) and (113,5,7,9). In particular the width failure is not caused by a hidden interval in one lane.

## The separate fixed-bank cost

If instead one wants to **decide the threshold for an arbitrary tape** under two lies, the invariant pair-query graph in each nontrivial lane must be 5-edge-connected. Distinct lane states answer differently exactly on a cut. Conversely, the threshold-crossing cut construction in the one-lie result applies unchanged; distance at most four gives two wrong reports on each of a common pair of transcripts. So 5-edge-connectivity is necessary and sufficient even without recovering the whole tape.

A simple bank exists iff n≥6, with exactly ceil(5n/2) queries. Start with the square of the n-cycle. Every singleton cut has four edges; every cut with both shores of size at least two has at least six: if the cyclic boundary has two edges they are nonadjacent and the step-two boundary has four; if it has four edges the step-two boundary has at least two; six or more require nothing further. Add an opposite matching for even n, or the minimum edge cover of the Hamiltonian cycle of step (n−1)/2 for odd n. These added edges are outside the cycle square. The degree-sum bound proves minimality. For n=2,3,4,5 the same ceiling is attained with multiplicities: five parallel edges; triangle multiplicities 3,3,2; K4 plus a doubled cycle; K5 plus a doubled minimum edge cover. At q=342 the fixed-bank cost is therefore 10·53+6·55=**860**, compared with 326 for the per-tape adjacent guarantee at that width. These are different tasks.

## Exact prime replay (C++17)

```cpp
#include <bits/stdc++.h>
using namespace std;
array<int,5> f(unsigned char* a,int q){
 int sum=0,top=0,next=0,two=0;
 for(int j=0;j<16;j++){
  int s=0,lo=0,hi=0,up=0,dn=0;
  for(int r=j;r<q;r+=16){s+=a[r]?-1:1;up=max(up,s-lo);dn=min(dn,s-hi);lo=min(lo,s);hi=max(hi,s);}
  int b=abs(s);sum+=b;int F=(max(abs(s-2*lo),abs(s-2*hi))-b)/2;
  int G=(max(abs(s-2*up),abs(s-2*dn))-b)/2;
  if(F>top){next=top;top=F;}else next=max(next,F);two=max(two,G);
 }
 int B=(q-sum)/2;return {B,top,two,top+next,B-max(two,top+next)};
}
int main(){
 const int X=30000000,Q=384;vector<char> c(X+1);vector<int> p;vector<unsigned char>w;
 for(int n=3;n<=X;n+=2)if(!c[n]){
  p.push_back(n);w.push_back(n>>1&1);
  if(1LL*n*n<=X)for(int j=n*n;j<=X;j+=2*n)c[j]=1;
 }
 for(int t=1;t<(int)w.size();t*=2)for(int i=0;i<(int)w.size();i++)if(i&t)w[i]^=w[i^t];
 unsigned char row[Q]={};int cap=0,early=INT_MAX;vector<int> fail341,tight342;
 for(int m=0;m<(int)p.size();m++){
  if(m)cap=max(cap,(p[m]-p[m-1])/2);
  auto x=w[m];for(int r=0;r<Q;r++){auto y=row[r];row[r]=x;x^=y;}
  if(m<331)continue;int need=max(cap,m+1<(int)p.size()?(p[m+1]-p[m])/2:0)-1;
  if(m<Q)early=min(early,f(row,331)[4]-need);
  if(m<342)continue;auto c=f(row,341);auto d=f(row,342);if(c[4]<need){cout<<"FAIL341 "<<p[m]<<" "<<m<<" "<<need<<" ";for(auto t:c)cout<<t<<" ";cout<<": ";for(auto t:d)cout<<t<<" ";cout<<endl;}int j=342;auto b=d;
  while(b[4]<need&&j<min(Q,m))b=f(row,++j);
  if(b[4]<need){fail++;continue;}
  if(j>best){best=j;eq=0;cout<<p[m]<<" "<<m<<" "<<j<<" "<<need<<" ";for(auto t:f(row,j-1))cout<<t<<" ";cout<<": ";for(auto t:b)cout<<t<<" ";cout<<endl;}
  if(b[4]==need){eq++;if(j>=335)cout<<"eq "<<p[m]<<" "<<j<<" "<<b[4]<<endl;}
 }
 cout<<"SUMMARY "<<p.size()<<" "<<best<<" "<<fail<<" "<<eq<<" "<<early<<endl;
}

```
