# Exact six-extra-prime fold-39 density, including the exceptional prime 101

Take exactly six distinct added primes q>99 on the 7# wheel, and condition on the old-wheel anchor surviving. Put t_q=1/(q−1) and write e_j for the elementary symmetric functions of the six weights. The [occupancy transform](https://github.com/eliottcassidy2000/math/blob/f724cf32cfd7f24490cb3cc19b853ada943f7a63/research/gilbreath-large-prime-deletion-density-all-order-occupancy-transform.md) and the completed six-deletion census give this exact histogram:

| Fold-39 value | All q≥103 | Correction if 101 is present |
|---:|---|---:|
| 4 | 2e₄−20e₅−5900e₆ | +150e₆ |
| 6 | 170e₅−31410e₆ | −25e₆ |
| 8 | 30e₅−960e₆ | 0 |
| 10 | 5e₅−495e₆ | 0 |
| 12 | 240e₆ | 0 |
| All nonbinary | **2e₄+185e₅−38525e₆** | **+125e₆** |

In particular 12 occurs in every such six-prime bank and no value above 12 occurs at that row. These are exact anchored periodic-tail densities, not claims about genuine prime gaps.

### Six distinct masks

A fold-39 apex depends on the first 41 surviving sites, anchor included. For six deletions ending at slot 46, enumerate every 6-subset of indices 1 through 45 on each old-wheel phase; reflection sends i to 1−i mod 48 and a deleted index j to 46−j. It pairs all phases with no fixed phase and preserves the apex by reversing its input gap row. The full count is 390,962,880 windows, giving histogram at 0,2,4,6,8,10,12 respectively:
`202886564,188072128,2878,796,446,52,16`.
If slot 46 is deleted, the calculation uses just five deletions in the first 45 slots. The [previous census](https://github.com/eliottcassidy2000/math/blob/fd6345fc72c43249d82b7a6b80e43b756c7046b8/research/gilbreath-five-large-primes-exact-fold39-density-and-histogram.md) adds `164,68,12,2,0` nonbinary masks. Thus N₆=4,434 and the sixth coefficient is 15·4,434−105,035=−38,525. The five entries of the histogram apply the same calculation separately.

### Why 101 is different

All six-prime windows with q≥103 obey the one-hit law through slot 46: the maximal span is 204 and differences of odd sites are even. For q=101 the 202-spaced slot pairs through slot 46 are:
* anchor 0 with slot 45, at phases 4,25,46;
* a pair of positive slots 1 and 46, at phases 3,24,45;
* anchor 0 with slot 46, which never matters with only five other primes.

The span is under 202 through 44 gaps, so no other pair can matter. In the first three phases the anchor forbids a deletion of slot 45. The difference from the fictitious one-hit law is nonzero only when the other five primes delete five distinct slots in 1..44, and is the change from using slot 46 to using slot 45 as the final survivor. In the next three phases the true 101-hit deletes 1 and 46 together; compared with the two fictitious individual hits and the idle adjustment, the difference is nonzero only when the other five primes delete distinct sites in 2..45. It is then the change from using slot 46 to using slot 47 as the final survivor. All five other primes are used on those internal sites, so none can delete this extra slot. A 101-collision with slot 47 alone cannot matter: unless 46 was also deleted, the apex stops by 46, and 101 cannot hit both 46 and 47. These are exact corrections, all of degree six.

The signed census over the six relevant phases is −103660 at 0, +103610 at 2, +60 at 4 and −10 at 6. Multiply by 5!/48·e₆. That gives +150e₆ at 4 and −25e₆ at 6. The key bookkeeping distinction is between changing the deletion **mask** and changing the identity of the last surviving site, as in the [aperiodic edge diagnostic](https://github.com/eliottcassidy2000/math/blob/aff0dbc38619fed382f99d91d0792944d6e6597f/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md).

### Exact C++ replays

Compile each separately with `g++ -O3 -mavx2 -fopenmp`. In each vector, lanes represent distinct windows, not separate gaps of one window. Unsigned saturating differences in both orders, ORed together, give the exact absolute difference.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <immintrin.h>
using U=uint8_t;
using namespace std;
int main(){
 vector<int> g={2};for(int p:{3,5,7}){vector<int>b;int s=1,d=0;for(int j=0;j<p;++j)for(int x:g){d+=x;s=(s+x)%p;if(s){b.push_back(d);d=0;}}assert(!d);g=b;}
 uint64_t total[48][256]={},checked[48]={};
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<48;i++){
   int mirror=(49-i)%48;if(i>mirror)continue;
   int gs[47]={};for(int j=1;j<=46;j++)gs[j]=gs[j-1]+g[(i+j-1)%48];
   alignas(32) U buf[40][32]; alignas(32) U row[32];
   int n=0;uint64_t H[256]={},count=0;
   auto flush=[&](){
     __m256i V[40];for(int j=0;j<40;j++)V[j]=_mm256_load_si256((__m256i*)buf[j]);
     for(int r=39;r>0;r--)for(int j=0;j<r;j++)
       V[j]=_mm256_or_si256(_mm256_subs_epu8(V[j],V[j+1]),_mm256_subs_epu8(V[j+1],V[j]));
     _mm256_store_si256((__m256i*)row,V[0]);for(int j=0;j<n;j++)H[row[j]]++;
     count+=n;n=0;
   };
   for(int a=1;a<=40;a++)for(int b=a+1;b<=41;b++)for(int c=b+1;c<=42;c++)
   for(int d=c+1;d<=43;d++)for(int e=d+1;e<=44;e++)for(int f=e+1;f<=45;f++){
     int del[7]={a,b,c,d,e,f,47},k=0,t=0,old=0;
     for(int j=1;j<=46;j++){
       if(j==del[k]){k++;continue;}
       buf[t++][n]=gs[j]-gs[old];old=j;
     }
     if(++n==32)flush();
   }
   if(n){for(int j=0;j<40;j++)for(int k=n;k<32;k++)buf[j][k]=0;flush();}
   for(int v=0;v<256;v++)total[i][v]=total[mirror][v]=H[v];
   checked[i]=checked[mirror]=count;
 }
 uint64_t val[256]={},cnt=0;for(int i=0;i<48;i++){assert(checked[i]==8145060);cnt+=checked[i];for(int v=0;v<256;v++)val[v]+=total[i][v];}
 uint64_t chk=0;for(int v=0;v<256;v++){chk+=val[v];if(val[v])cout<<v<<":"<<val[v]<<" ";}cout<<"total "<<cnt<<"\n";assert(cnt==chk);
}

```

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <immintrin.h>
using U=uint8_t;
using namespace std;
int main(){
 vector<int> g={2};for(int p:{3,5,7}){vector<int>b;int s=1,d=0;for(int j=0;j<p;++j)for(int x:g){d+=x;s=(s+x)%p;if(s){b.push_back(d);d=0;}}assert(!d);g=b;}
 const int phase[6]={4,25,46,3,24,45};
 int64_t D[6][256]={};
 #pragma omp parallel for
 for(int a0=0;a0<6;a0++){
  const int i=phase[a0],   lo=a0<3?1:2, hi=a0<3?44:45, mid=a0<3?45:46, sgn=a0<3?1:-1;
  int gs[48]={};for(int j=1;j<=47;j++)gs[j]=gs[j-1]+g[(i+j-1)%48];
  alignas(32) U buf[40][32],delta[32],row[32];
  int n=0; uint64_t count=0;
  auto flush=[&](){for(int mode=0;mode<2;mode++){
    __m256i V[40];for(int j=0;j<40;j++)V[j]=_mm256_load_si256((__m256i*)buf[j]);
    if(mode)V[39]=_mm256_add_epi8(V[39],_mm256_load_si256((__m256i*)delta));
    for(int r=39;r>0;r--)for(int j=0;j<r;j++)V[j]=_mm256_or_si256(_mm256_subs_epu8(V[j],V[j+1]),_mm256_subs_epu8(V[j+1],V[j]));
    _mm256_store_si256((__m256i*)row,V[0]);for(int j=0;j<n;j++)D[a0][row[j]]+=mode?-sgn:sgn;
   }count+=n;n=0;};
  for(int a=lo;a<=hi-4;a++)for(int b=a+1;b<=hi-3;b++)for(int c=b+1;c<=hi-2;c++)for(int d=c+1;d<=hi-1;d++)for(int e=d+1;e<=hi;e++){
   int del[6]={a,b,c,d,e,99},k=0,t=0,old=0;
   for(int j=lo;j<=mid;j++){if(j==del[k]){k++;continue;}buf[t++][n]=gs[j]-gs[old];old=j;}
   assert(t==40);delta[n]=gs[mid+1]-gs[mid];if(++n==32)flush();
  }
  if(n){for(int k=n;k<32;k++){delta[k]=0;for(int j=0;j<40;j++)buf[j][k]=0;}flush();}
  assert(count==1086008);
 }
 int64_t V[256]={};for(int i=0;i<6;i++){cout<<phase[i]<<":";for(int j=0;j<256;j++){V[j]+=D[i][j];if(D[i][j])cout<<" "<<j<<":"<<D[i][j];}cout<<"\n";}
 cout<<"total";for(int j=0;j<256;j++)if(V[j])cout<<" "<<j<<":"<<V[j];cout<<"\n";
}

```
