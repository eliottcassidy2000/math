# The complete 31# Gilbreath wheel locks at fold 75

The infinite Eratosthenes model retaining primes through 31 and then all integers coprime to 31# satisfies the left-edge rule at every depth. Numbering the initial gap row zero, **fold 75 is the first with only 0 and 2 outside the leading 1**. The circular period contains **30,656,102,400 gap positions**. This extends the [23# and 29# full-period checks](https://github.com/eliottcassidy2000/math/blob/1be0c80b906b096cccc1a939ef7dc24c4ec3bed5/research/littlewood-gilbreath-23-and-29-primorial-wheels-full-period-wall.md) and the finite-sieve model in [Granville, §2](https://arxiv.org/html/2607.04166v3#S2). This is not a certification for the actual primes after the two sequences diverge.

## How the streaming check covers the full circle

Index circular gaps (g_i) by the ordered reduced residues starting at 1. Reflection of residues (r\mapsto 31\#-r) gives (g_i=g_{-2-i}) with indices taken modulo the period (L). After (t) forward absolute-difference folds the reflection is (i\mapsto-2-t-i), by induction on the two adjacent inputs. Thus for each (t\le T), reading indices from (-T-2) through (L/2-1) and taking their reflected images covers the whole row. The extra negative indices are not optional: the axis moves with every fold. Their input gaps are just (g_{-1}=2) and (g_{-j}=g_{j-2}) for (j\ge2).

Store only the completed 29# gap cycle (about 1 GB). Stream it repeatedly with the running residue mod 31, keeping the cumulative gap between surviving residues. Each of fifteen full 29# physical intervals and a half interval generates contiguous output gaps; a small halo crosses their boundaries. Inside each interval use disjoint core tiles and append (T=128) extra input gaps to each. A depth-(t) output depends only on (t+1) consecutive inputs, so the halo gives exact folded values on the core for (t\le T). At a given depth test the whole remaining tile **including its shrinking halo**. This may inspect a few extra legitimate sites, but cannot give a false global minimum: a nonbinary inspected halo is still a nonbinary site on the true circle, and the cores plus reflections cover the whole circle. Once a remaining tile is binary every reachable entry stays binary. Its first binary depth is therefore a certificate for that tile; taking the maximum gives exactly the first binary depth of the circular tail.

The independent length count is (15,328,051,201) streamed core gaps, covering the first half period plus one extra. The sixteen shard maxima in order were

```
68 75 72 71 75 71 71 74 74 67 70 72 68 75 68 63
```

The small true prefix is computed separately with the original seam and the first 75 needed tail gaps. Every earlier leading entry is 1 and the prefix too is binary beyond the leading entry at 75. The elementary absorbing-state argument then keeps all following leading values equal to 1. The [exact binary-regime recurrence time](https://github.com/eliottcassidy2000/math/blob/b89d6ce77b7785761c3f93e0dc2789fb43767f86/research/hardy-gilbreath-primorial-wheels-exact-time-preperiod.md) is a different clock; locking does not say that the whole row is already periodic in time.

Build with `g++ -O3 -mavx2 -fopenmp`. AVX2 simply computes the OR of the two unsigned saturating differences, which equals the ordinary absolute difference byte by byte.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <omp.h>
#include <immintrin.h>
using namespace std;
constexpr int T=128, CORE=1<<18;
using Byte=uint8_t;
void fold_row(vector<Byte>& w,size_t n){
 size_t j=0;
 for(;j+32<=n;j+=32){
  auto a=_mm256_loadu_si256((const __m256i*)(w.data()+j));
  auto b=_mm256_loadu_si256((const __m256i*)(w.data()+j+1));
  auto c=_mm256_or_si256(_mm256_subs_epu8(a,b),_mm256_subs_epu8(b,a));
  _mm256_storeu_si256((__m256i*)(w.data()+j),c);
 }
 for(;j<n;j++)w[j]=abs(int(w[j])-int(w[j+1]));
}
bool over2(const vector<Byte>& w,size_t n){
 auto lim=_mm256_set1_epi8(2);
 size_t j=0;
 for(;j+32<=n;j+=32){
  auto a=_mm256_loadu_si256((const __m256i*)(w.data()+j));
  if(!_mm256_testz_si256(_mm256_subs_epu8(a,lim),_mm256_set1_epi8(-1)))return true;
 }
 for(;j<n;j++)if(w[j]>2)return true;
 return false;
}
int depth(vector<Byte>& w,size_t core){
 assert(w.size()==core+T);
 for(int t=0;t<=T;t++){
  size_t n=core+T-t;
  if(!over2(w,n))return t;
  if(t<T)fold_row(w,n-1);
 }
 return T+1;
}
int main(){
 const int ps[]={2,3,5,7,11,13,17,19,23,29,31};
 uint64_t W=2;
 vector<Byte> g{2};
 for(int q:ps){
  if(q==2||q==31)continue;
  vector<Byte> b;b.reserve(g.size()*(q-1));
  int residue=1;uint64_t dist=0;
  for(int j=0;j<q;j++)for(Byte u:g){
   dist+=u;residue=(residue+u)%q;
   if(residue){assert(dist<=255);b.push_back((Byte)dist);dist=0;}
  }
  assert(dist==0 && b.size()==g.size()*(q-1));
  W*=q;g.swap(b);
 }
 printf("Base W=%llu gaps=%zu\n",(unsigned long long)W,g.size());fflush(stdout);
 vector<Byte> head;int cur=1,prev=1;
 for(size_t i=0;head.size()<2*T+10;i++){
  cur+=g[i];if(cur%31){head.push_back(cur-prev);prev=cur;}
 }
 // Cover g31^t at indices -(T+2) through -1 using initial reflection
 vector<Byte> neg;
 for(int j=T+2;j>=2;j--)neg.push_back(head[j-2]);
 neg.push_back(2);
 neg.insert(neg.end(),head.begin(),head.begin()+T);
 int dm=depth(neg,T+2);
 uint64_t total=0;
 const uint64_t mid=(31*W)/2;
 #pragma omp parallel for schedule(dynamic,1) reduction(max:dm) reduction(+:total)
 for(int shard=0;shard<=15;shard++){
  uint64_t x=shard*W+1,end=(shard<15?(shard+1)*W+1:mid);
  int r=x%31;uint64_t prev=x-(r==0?2:0);
  int add=(shard==15?2:0);
  size_t i=0,pending=0;
  uint64_t cores=0;int local=0,left=T;
  vector<Byte> buf,scratch;buf.reserve(CORE+T);scratch.reserve(CORE+T);
  for(;;){
   Byte u=g[i++];if(i==g.size())i=0;
   x+=u;r+=u;if(r>=31)r-=31;if(r>=31)r-=31;
   assert(r>=0&&r<31);
   if(!r)continue;
   assert(x-prev<=255);buf.push_back((Byte)(x-prev));prev=x;
   if(x<=end || add>0){
    if(x>end)add--;
    pending++;cores++;
   }else left--;
   if(buf.size()==CORE+T){
    scratch=buf;local=max(local,depth(scratch,CORE));
     // Remaining entries are a future halo.
    pending-=CORE;
    buf.erase(buf.begin(),buf.begin()+CORE);
   }
   if(left==0)break;
  }
  assert(buf.size()==pending+T);
  if(pending){scratch=buf;local=max(local,depth(scratch,pending));}
  total+=cores;dm=max(dm,local);
  #pragma omp critical
  { printf("shard %d core=%llu lock=%d\n",shard,(unsigned long long)cores,local);fflush(stdout); }
 }
 assert(total==15*g.size()+1);
 assert(dm<=T);
 // Prefix folds require just the next dm members of the periodic tail.
 int first=1;size_t k=0;
 while(first<=31)first+=head[k++];
 vector<int> a;
 for(size_t j=1;j<sizeof(ps)/sizeof(ps[0]);j++)a.push_back(ps[j]-ps[j-1]);
 a.push_back(first-31);
 for(int j=0;j<dm;j++)a.push_back(head[k+j]);
 for(int t=0;t<=dm;t++){
  assert(a[0]==1);
  if(t==dm)assert(all_of(a.begin()+1,a.end(),[](int x){return x==0||x==2;}));
  for(size_t j=0;j+1<a.size();j++)a[j]=abs(a[j]-a[j+1]);
  a.pop_back();
 }
 printf("31#=%llu phi=%llu coverage=%llu tail-lock=%d leading prefix verified\n",
        (unsigned long long)(31*W),(unsigned long long)(30*g.size()),(unsigned long long)total,dm);
}
```
