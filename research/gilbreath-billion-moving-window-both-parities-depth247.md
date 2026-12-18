# Both parities through depth 50,522,446 on one actual prime window

This extends the [30-million both-parities replay](https://github.com/eliottcassidy2000/math/blob/a6b756e34d9e2fc57c6234c01e6bd78e8e13908a/research/hardy-gilbreath-both-parities-wide-actual-prime-runway.md) on the same start, following the [binary runway in the concept atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c4036a2763011cd4ba5800364adef8577436c491/abstract-concepts/gilbreath-depth122-actual-binary-lane-runway.md). Let depth zero be the consecutive odd **half-gaps**, and index every row from its left edge. From prime **4,640,443** through the largest prime below a billion, **999,999,937**, there are 50,522,447 half-gaps. The only leading entry above one from depth 122 to the end of this window is the original 2 at depth 123. More precisely:

- Depth 246 has exactly one nonbinary cell. Depth **247** is the first fully binary row, with 50,522,200 cells. No earlier row could have been fully binary, because binary rows fold to binary rows.
- From depth 247 through **50,522,446** there are **25,260,995** leading ones and **25,261,205** leading zeros. The last bit is 0.
- The longest zero run in that tail has length **25**, first starting at depth **11,637,709**; the longest one run has length **23**, first starting at depth **16,394,389**. Because every entry in that tail is 0 or 1, the very same length 25 is its exact maximal consecutive divisibility run for **every odd prime**. These are depth-direction runs at one fixed moving start, not across-start horizontal runs. No uniform estimate or statement about the prime-2 wall follows.

## Certification

Run ordinary integer adjacent differences for the first 247 rows. No modulus or approximate parity is used before the row is binary. From a binary base row `a`, the leading bit after another `t` folds is the XOR of `a[s]` over the bit-submasks `s` of `t`. This follows from linearity and the mod-two factorization of `(1+X)^t`. Computing every leading bit is the in-place subset XOR transform, not a second triangular scan. Truncating it to `0 <= t < len(a)` is exact because `s<=t` for all submasks. An independent direct JavaScript fold on the prefix through prime 15,014,551 found its first binary row at 146 and its final four leading bits all 1. The wider window therefore preserves that prefix while exposing new far-right hot sites.

The absence of hot leading entries is stronger than the mere parity information at those depths; the sharply measured runs only apply when the binary hypothesis has already been checked. In particular, no claim about general Cramér-scale gaps or arbitrary moving starts is made here.

## Standalone C++ replay

```cpp
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int cap=argc>1?atoi(argv[1]):1000000000,start=4640443;
 vector<bool> c((cap>>1)+1);
 for(int p=3;1LL*p*p<=cap;p+=2)if(!c[p>>1])for(int64_t j=1LL*p*p;j<=cap;j+=2*p)c[j>>1]=true;
 vector<uint16_t>a; int prev=0;
 for(int p=start;p<=cap;p+=2)if(!c[p>>1]){if(prev)a.push_back((p-prev)/2);prev=p;}
 cout<<"lastPrime "<<prev<<" gaps "<<a.size()<<endl;
 vector<pair<int,int>> h;
 size_t len=a.size(), hot=0; int k=0;
 for(;;k++){
  hot=0; int mx=0;
  for(size_t i=0;i<len;i++){hot+=a[i]>1;mx=max(mx,int(a[i]));}
  if(k>=122&&a[0]>1)h.emplace_back(k,a[0]);
  if(k%10==0||k>=120)cout<<k<<' '<<hot<<' '<<mx<<' '<<a[0]<<endl;
  if(!hot)break;
  --len;
  for(size_t i=0;i<len;i++)a[i]=a[i]>=a[i+1]?a[i]-a[i+1]:a[i+1]-a[i];
 }
 for(size_t b=1;b<len;b*=2)for(size_t i=b;i<len;i+=2*b)for(size_t j=i;j<min(i+b,len);j++)a[j]^=a[j-b];
 size_t ones=0,best[2]={},where[2]={},cur=0;int prevBit=-1;
 for(size_t i=0;i<len;i++){int x=a[i];ones+=x;cur=x==prevBit?cur+1:1;prevBit=x;if(cur>best[x]){best[x]=cur;where[x]=k+i+1-cur;}}
 cout<<"tail "<<k<<' '<<k+len-1<<" ones "<<ones<<" zeros "<<len-ones<<" last "<<a[len-1]<<endl;
 cout<<"best 0 "<<best[0]<<' '<<where[0]<<" best 1 "<<best[1]<<' '<<where[1]<<endl;
 cout<<"early hot ";for(auto[x,y]:h)cout<<x<<':'<<y<<' ';cout<<endl;
}
```
