# The full 23# and 29# wheels reach the Gilbreath binary wall

Keep every prime at most (p), then all integers larger than (p) coprime to (p\#). This is the finite Eratosthenes model in [Vincent Granville, Theorems 2.3–2.4](https://arxiv.org/html/2607.04166v3#S2), where the explicit verification is through (p=19). The full infinite model also has leading entry 1 on every absolute-difference row for **(p=23) and (p=29)**. It first locks into the binary tail at **56 and 68 further folds of the initial gap row**, respectively. These results do not extend to the actual prime sequence beyond the initial prime prefix shared with each model.

| (p) | physical wheel length | gap period length | first binary row, with initial gap row numbered 0 |
|---:|---:|---:|---:|
|19|9,699,690|1,658,880|40|
|23|223,092,870|36,495,360|56|
|29|6,469,693,230|1,021,870,080|68|

The verification keeps the **actual leading prefix and its seam**. Build the circular gap tape of integers coprime to the wheel, starting at residue 1. To add a prime (q), concatenate (q) old wheel copies and discard positions divisible by (q), accumulating their two adjacent gaps into one. The residue 1 at the wraparound remains. Rotate to the first survivor above (p), and prepend the exact gaps through the small primes and from (p) to that survivor. When applying a fold, transform the circular part using its wrap and update the last prefix gap using the *first* entry of the old circular part. Locality makes this representation exact for the infinite tape, regardless of how many times the circle has turned.

Stop after a leading value other than 1 (failure) or with every other value at most 2. Every other gap remains even under the fold, so in the latter case all other values belong to 0 and 2. That set is closed under the fold and either neighbor keeps the leading 1 unchanged. The code checks every full circular row, not just a random sample. Through 29 it reproduced the locks at (0,1,2,14,15,21,36,40,56,68) for the first ten cutoffs. The row at depth 68 is the first with the prefix and tail jointly in the binary regime.

Compiler options used: `g++ -O3 -mavx2 -fopenmp`. Two byte arrays store the circular state and a third stores the original wheel during the replay. AVX2 computes the absolute difference exactly as the OR of the two unsigned saturating differences; one is necessarily zero. Tail wrap is stored before the parallel update. The replay takes an optional final prime cutoff argument, 29 by default.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
#include <immintrin.h>
using namespace std;
int main(int argc,char**argv){
 int limit=argc>1?atoi(argv[1]):29;
 const int ps[]={2,3,5,7,11,13,17,19,23,29};
 uint64_t W=2;
 vector<uint8_t> g{2};
 vector<int> p{2};
 for(int q:ps){
  if(q>limit)break;
  if(q!=2){
   vector<uint8_t> b;
   b.reserve(g.size()*(q-1));
   int residue=1;
   uint64_t dist=0;
   for(int j=0;j<q;j++)for(uint8_t u:g){
     dist+=u;residue=(residue+u)%q;
     if(residue){if(dist>255)return 2;b.push_back((uint8_t)dist);dist=0;}
   }
   assert(dist==0 && b.size()==g.size()*(q-1));
   W*=q;g.swap(b);p.push_back(q);
  }
  int start=1;size_t k=0;
  while(start<=q)start+=g[k++];
  vector<int> a;
  for(size_t i=1;i<p.size();i++)a.push_back(p[i]-p[i-1]);
  a.push_back(start-q);
  const size_t n=g.size();
  vector<uint8_t> src(n+1),dst(n+1);
  copy(g.begin()+k,g.end(),src.begin());
  copy(g.begin(),g.begin()+k,src.begin()+n-k);
  printf("p=%d W=%llu phi=%zu prefix=%zu\n",q,(unsigned long long)W,n,a.size());
  fflush(stdout);
  for(int t=0;t<=200;t++){
    uint8_t mx = 0;
    #pragma omp parallel for reduction(max:mx) schedule(static)
    for(size_t i=0;i<n;i++)if(src[i]>mx)mx=src[i];
    int pm=a.size()==1 ? 0 : *max_element(a.begin()+1,a.end());
    if(a[0]!=1||max((int)mx,pm)<=2||t%10==0){
     printf("t=%d lead=%d tailmax=%d prefmax=%d\n",t,a[0],mx,pm);fflush(stdout);
    }
    if(a[0]!=1||max((int)mx,pm)<=2)break;
    src[n]=src[0];
    auto v=src.data();auto w=dst.data();
    #pragma omp parallel for schedule(static)
    for(size_t i=0;i<n;i+=32){
     if(i+32<=n){
       __m256i A=_mm256_loadu_si256((__m256i*)(v+i)), B=_mm256_loadu_si256((__m256i*)(v+i+1));
       _mm256_storeu_si256((__m256i*)(w+i),_mm256_or_si256(_mm256_subs_epu8(A,B),_mm256_subs_epu8(B,A)));
     }else for(size_t j=i;j<n;j++)w[j]=abs((int)v[j]-(int)v[j+1]);
    }
    for(size_t i=0;i<a.size();i++)a[i]=abs(a[i]-(i+1<a.size()?a[i+1]:src[0]));
    src.swap(dst);
  }
 }
}
```
