# The cap handoff through eight million consecutive primes

Finite check, not an assertion about the infinite prime array. Counts include prime 2, and the prime row has depth zero. A cell at depth d and index i starts at prime p_(i+1) and ends at p_(i+d+1). We extended the [one million cap-six certificate](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) to the first eight million consecutive primes, ending at 141,650,939. An independent single-array JavaScript run through four million agreed with the two-array C++ replay below on all common cases.

| Prime count | First cap 8 | First cap 6 | First cap 4 | Cap-6 high-bit reads with parity | Cap-4 high-bit reads with parity |
|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 139 | 141 | 145 | 4 | 1 |
| 1,500,000 through 5,000,000 | 159 | 161 | 161 | 7 | 5 |
| 6,000,000 through 8,000,000 | 169 | 171 | 172 | 4 | 0 |

For the ranges in the table, we computed included checkpoints 1.5, 2, 3, 4, 5, 6, and 8 million. Equality of the minimal entry depths throughout each range follows by nesting prefixes and monotonicity of the cap. Equality of the minimum certificate read count throughout each range follows from the same cap row, the common initial condition and the reported record interval list; extending the prefix can only add constraints, since each shortened final block extends to the same or a greater length. The endpoint read counts agree.

## Locate the first obstruction instead of extrapolating

The first prefix that invalidates cap eight at depth 139 is prime count **1,094,422**, with an entry of **16**; the same prime count invalidates cap six at depth 141, with a **12**. The first failure of the newer cap-eight row at depth 159 is prime count **5,418,139**, with a **10**. The cap-six row at depth 161 actually has cap four through prefix 5,418,138; a **6** at 5,418,139 breaks that stronger cap, and the first height **8** enters at **5,418,143**. The frontier records the earliest prime *prefix length* that contains the offending cell; this is not the seed or time address of a parity block.

At eight million, the depth-171 cap-six certificate has one forced initial bit plus separator coordinates 1, 3 and 33; the longest required record block has length 25. One fold deeper, the entire finite row has cap four and its very first off-wall entry is 2. The [cap-four wall criterion](https://github.com/eliottcassidy2000/math/commit/779d62) then proves the entire remaining finite wall, with **no extra high-bit reads once cap and parity are supplied**: at cap four, an odd divided height can only be 1. More generally if the first odd divided height is at j, safety is equivalent to every earlier divided height being zero. Those earlier j positions are each freely 0 or 2 given parity/cap, so a coordinate certificate needs exactly j reads, and a fixed XOR certificate likewise needs rank j on those positions. The same row with cap six supplied instead has extra invisible possibilities; changing the cap is information, not a free compression.

No complete aligned parity block of width 32 was zero at any tested cap-six handoff, but the handoff depth itself changed twice, and the old depth-141 row genuinely exceeds its former cap. None of these finite facts estimates the cap at unbounded prime ranks or proves uniform Pascal gaps.

## Standalone replay (C++17)

The code sieves the prime list, folds the common maximal row, verifies the early leading 1 at every step, and computes the parity block certificates of the selected prefixes. A future comparison should record the earliest cap-breaking cell and both handoff depths, not assume a carried-forward cap. Compile with `g++ -O3 -std=c++17`.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <array>
using namespace std;
int main() {
 const int L=145000000, N=8000000;
 const vector<int> goals={1000000,1500000,2000000,3000000,4000000,5000000,6000000,8000000};
 vector<uint8_t> sieve((L+1)/2);vector<int> p;p.reserve(N);p.push_back(2);
 for(int i=3;i<=L&&(int)p.size()<N;i+=2) if(!sieve[i/2]) {
   p.push_back(i); if(1LL*i*i<=L) for(int j=i*i;j<=L;j+=i+i)sieve[j/2]=1;
 } assert((int)p.size()==N);
 vector<uint16_t> a(N-1),b(N-1);for(int i=0;i<N-1;++i){const int g=p[i+1]-p[i];assert(g<65536);a[i]=g;}
 vector<array<int,3>> entry(goals.size());int n=N-1;
 for(int d=1; ;++d,--n){
  assert(a[0]==1);
  array<int,3> front{};int newHeight=0; int i=1;
  for(int g=0;g<(int)goals.size();++g){
   for(;i<goals[g]-d;i++) {int x=a[i]; newHeight=max(x,newHeight); for(int j=0;j<3;++j)if(!front[j]&&x>8-2*j)front[j]=i;}
   for(int j=0;j<3;++j)if(!entry[g][j]&&newHeight<=8-2*j)entry[g][j]=d;
   if(entry[g][2]==d){int k=1;while(k<goals[g]-d&&!a[k])++k;
      assert(k<goals[g]-d && a[k]==2);cout<<"cap4first "<<goals[g]<<" "<<d<<" "<<k-1<<" "<<a[k]<<"\n";}
    if(entry[g][1]==d){
      int len=goals[g]-d-1; vector<uint8_t> q(len);vector<int> last(len);
      for(int k=0,r=-1;k<len;++k){int x=a[k+1]/2; if(x==1||x==2)r=k;last[k]=r;q[k]=x&1;}
      for(int s=1;s<len;s*=2)for(int k=0;k<len;k+=2*s)for(int j=k+s;j<min(k+2*s,len);++j)q[j]^=q[j-s];
      int first=-1,prev=-1,best=0,when=-1,y=-1,zc=0; vector<int> hit;
      for(int j=0;j<=len;++j){if(j<len&&!q[j])continue;if(first<0){first=j; for(int k=0;k<first;++k) assert(a[k+1]<=2);}
        if(prev>=0&&j-prev>best){for(int k=best;k<j-prev;++k)if(y<k){y=last[prev+k];assert(y>=k);hit.push_back(y);} best=j-prev;when=prev;}prev=j;}
      for(int j=0;j+32<=len;j+=32)if(none_of(q.begin()+j,q.begin()+j+32,[](int x){return x;}))zc++;
      cout<<"cap6 "<<goals[g]<<" prime "<<p[goals[g]-1]<<" d "<<d<<" max "<<newHeight<<" first "<<first<<" record "<<best<<"/"<<when<<" zero32 "<<zc<<" hits";
      for(int v:hit)cout<<" "<<v;cout<<"\n";
   }
  }
  if(d==139||d==140||d==141||d>=155){cout<<"front "<<d;for(int j=0;j<3;++j){const int k=front[j];cout<<" "<<(k?k+d+1:0)<<":"<<(k?a[k]:0);}cout<<"\n";}
  if(entry.back()[2])break;
  for(int j=0;j+1<n;++j){int v=int(a[j])-a[j+1];b[j]=v<0?-v:v;}a.swap(b);
 }
 for(int j=0;j<(int)goals.size();++j){cout<<"depth "<<goals[j];for(int v:entry[j])cout<<" "<<v;cout<<"\n";}
}
```
