# Exact all-powers online recovery stays at row 129 after doubling to 16,777,216

The enlarged prime-power language needs the new binary depth 238, but its sharp **zero-lookahead exact-recovery depth stays 129**, unchanged from the [eight-million result](https://github.com/eliottcassidy2000/math/blob/c3903d4a4b3ddc3b10e85312bc4af44bcfb9aeb2/research/nemenyi-row129-all-prime-powers-exact-zero-delay.md). This is an independent full replay and adds exact-height recovery to [Neményi's doubled binary certificate](https://github.com/eliottcassidy2000/math/blob/c56507660f53643651148e33388d680a14a0d7c1/research/nemenyi-gilbreath-sixteen-million-all-prime-powers-row238-online.md).

The gap bands and anchor 3 are the observations. The only candidate filter is that all successive odd positions are primes or prime powers, with different bases allowed in the same tape. No endpoint or later bands are supplied. At each append evaluate the entire right-ending diagonal through order 238. Merge states only when position and every retained entry coincide. The update from U and new gap g is V[0]=g and V[r]=|U[r−1]−V[r−1]|, so the state is sufficient before any future appends. Consequently checking the right edge at every prefix checks every previously formed cell too. The actual register is tracked only to compare, not to reject candidates. Preallocate the sieve using the true fixture's endpoint plus 4N as a safe upper bound because each full gap changes by at most 4; the endpoint is not part of the acceptance test.

- All completed cells at order 129 agree with the true tape, as do all orders above it; row 129 itself needn't be binary.
- Sharpness is still the old pair at stop 4,692,521. The rightmost order-128 cell is 0 at actual endpoint 80,420,269 and 2 at the alternate prime endpoint 80,420,273. No earlier universal exact depth could work: a common row at smaller depth would force all higher rows to agree by deterministic forward differences.
- The highest nonbinary order is 237, with value 2 at stop 10,655,498. Order 238 is binary at every prefix, so the binary depth rises by 64 while the exact-recovery depth rises by zero.
- The first 238 leading half-gap apex values pass the binary test for all admissible histories. Parity then propagates the leading wall in the original full-gap array through the common binary row.
- The final endpoint is forced: 310,248,343. There were 17,404,930 accepted transitions, 139 transitions to prime powers, 89 merges, and at most four live exact registers. The replay at 8,388,608 independently matches the published 8,716,875 / 115 / 75 census.

This is not the eight-test wheel and is not an infinite renewal claim. It implies a dense one-erasure certificate at this cutoff because a composite with two distinct prime factors cannot survive the erasure of a single whole prime test if both factors are tested. It does not imply sparse or two-erasure certification.

## Full standalone replay (C++17)

```cpp
#include <bits/stdc++.h>
using namespace std; constexpr int N=16777216,E=310248343,M=E+4*N+8,D=238;
struct S{int p;array<uint8_t,D+1> u;};
int main(){
 vector<uint8_t> c(M/2+1),g(N);c[0]=1;for(int p=3;p*p<=M;p+=2)if(!c[p/2])for(int x=p*p;x<=M;x+=2*p)c[x/2]=1;
 for(int p=3;p*p<=M;p+=2)if(!c[p/2])for(long long h=1LL*p*p;h<=M;h*=p)c[h/2]=2;
 int j=0,cur=3;for(int p=5;j<N;p+=2)if(!c[p/2]){int v=(p-cur)/2;if(v>=256)abort();g[j++]=v;cur=p;}if(cur!=E)abort();
 S A[32]{},B[32]{};auto a=A,b=B;int trueIndex=0,sz=1,peak=1,truth=3,maxDiff=-1,maxHot=-1,dp=0,dq=0,di=0,dh=0,da=0,hi=0,hp=0,hv=0;long long states=0,powers=0,merge=0;
 a[0].p=3;
 for(int i=0;i<N;i++){
 int w=g[i], l=w<3?w:3+4*((w-3)/4)+(w-3)%2,h=w<3?w:l+2, cap=min(i,D),m=0; truth+=2*w;int tr=-1;
 for(int k=0;k<sz;k++)for(int v=l;v<=h;v+=2){
  int p=a[k].p+2*v;if(p>M||p<3)abort();const int t=c[p/2];if(t==1)continue;if(m>=31)abort();states++;powers+=(t==2);
  auto &u=b[m].u;u[0]=v;
  for(int d=1;d<=cap;d++)u[d]=abs(int(a[k].u[d-1])-int(u[d-1]));
  for(int d=cap;d>maxHot;d--)if(u[d]>1){maxHot=d;hi=i+1;hp=p;hv=u[d];break;}
  if(i<D&&u[i]>1)abort();
  int f=0;for(;f<m;f++)if(p==b[f].p&&memcmp(u.data(),b[f].u.data(),cap+1)==0)break;
  if(f==m)b[m++].p=p;else merge++;
  if(k==trueIndex && v==w)tr=f;
 }
 if(tr<0)abort();
 // Follow the true incoming register and its actual gap solely for comparison.
 if(b[tr].p!=truth)abort();
 for(int k=0;k<m;k++)if(k!=tr)for(int r=cap;r>maxDiff;r--)if(b[k].u[r]!=b[tr].u[r]){
   maxDiff=r;dp=b[k].p;dq=truth;di=i+1;dh=b[k].u[r];da=b[tr].u[r];break;
 }
 peak=max(peak,m);sz=m;trueIndex=tr;swap(a,b);
 if((i+1)%2097152==0)cout<<i+1<<' '<<truth<<' '<<states<<' '<<powers<<' '<<merge<<' '<<maxHot<<' '<<maxDiff<<endl;
 }
 cout<<"peak "<<peak<<"; hot "<<maxHot<<" at "<<hi<<' '<<hp<<' '<<hv<<"; diff "<<maxDiff<<" at "<<di<<' '<<dp<<' '<<dq<<' '<<dh<<' '<<da<<"; end";
 for(int i=0;i<sz;i++)cout<<' '<<a[i].p;cout<<endl;
}
```
