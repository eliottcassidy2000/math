# An exact Gilbreath transfer to every sufficiently large extra prime

Start from the wheel containing the retained primes through p and all later integers coprime to p#. Sieve it by one more prime q, keeping q itself and the original primes. At each cutoff p through 19, **every q above the stated threshold** gives an infinite sequence satisfying the leading-one rule with the indicated sharp first binary fold (initial gap row numbered zero).

| p | Bare lock | Sufficient strict lower bound on q | Exact one-extra-prime lock |
|---:|---:|---:|---:|
| 2 | 0 | 7 | 1 |
| 3 | 1 | 13 | 2 |
| 5 | 2 | 41 | 8 |
| 7 | 14 | 80 | 15 |
| 11 | 15 | 150 | 27 |
| 13 | 21 | 222 | 36 |
| 17 | 36 | 294 | 46 |
| 19 | 40 | 374 | 55 |

This gives infinitely many verified banks distinct from the [uninterrupted primorial models](https://github.com/eliottcassidy2000/math/blob/504a727f6b02305ff7d909cf480c35c03a88f633/research/littlewood-gilbreath-31-primorial-wheel-streaming-wall.md), within the [nonconsecutive prime-sieving setup of Granville](https://arxiv.org/html/2607.04166v3#S2). It does not justify adding a second untested prime or taking the limit to all primes.

## Transfer

A depth-t cell depends on t+1 new gaps, hence t+2 surviving positions. In the pure periodic tail, let D be the largest span of t+2 consecutive **old** gaps. For q>D the t+3 old sites in any such block contain at most one removed q-multiple, providing enough survivors and allowing just one gap merge. In the prefix, use the additional threshold that q exceed the last old number reached from the beginning of the cyclic tail using t+1 gaps. All windows starting before that tail then remain unchanged. The verified bare leading prefix therefore stays 1 before the new lock; once its neighbors are 0 or 2 the property is absorbing.

The worst single-deletion lock time is sharp for each such prime q, not merely a bound. Translate a marked old survivor by a multiple of p# so that it is divisible by q: p# is a unit mod q. Take this translate beyond the retained q itself. The requisite local window up to time t has diameter less than q, so the marked removal is isolated and realizes exactly the same obstruction to locking earlier. The tail checks are independent of the finite prefix phase; the prefix itself is unchanged through the specified time.

## Exact replay

At depth zero merge the old gaps at slots i,i+1 into slot i. On the left use the original reference tail, on the right the same tail shifted by one slot. At depth d the only potentially different positions are i-d through i. To advance them, put the untouched reference neighbors from old slots i-d-1 and i+2 (of depth d) at the ends of that finite block, then take adjacent absolute differences. This computes the complete exceptional block at depth d+1. The maximum over all old wheel slots is exact. The threshold is the larger of the maximal rolling physical diameter and the prefix endpoint; it is sufficient, not a claimed sharp threshold on q. The code uses `g++ -O3 -fopenmp`; a parallel run may report a different maximizing slot when there is a tie.

```cpp
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
using namespace std;
int main(){
 const int ps[]={2,3,5,7,11,13,17,19};
 vector<uint8_t> g{2};
 for(int p:ps){
   if(p!=2){
    vector<uint8_t> b; b.reserve(g.size()*(p-1));
    int s=1,v=0;
    for(int j=0;j<p;j++)for(auto x:g){v+=x;s=(s+x)%p;if(s){b.push_back(v);v=0;}}
    g.swap(b);
   }
   int T=2*p+100,L=g.size();
   vector<vector<uint8_t>> base{g};
   vector<int> max0{*max_element(g.begin(),g.end())};
   for(int j=0;j<T;j++){auto& b=base.back();vector<uint8_t> r(L);
    for(int i=0;i<L;i++)r[i]=abs(int(b[i])-int(b[(i+1)%L]));
    max0.push_back(*max_element(r.begin(),r.end()));base.push_back(move(r));
   }
   int best=0,arg=-1,nof=0;
   #pragma omp parallel
   {
    vector<uint8_t> x(T+2),y(T+2);
    #pragma omp for schedule(static)
    for(int i=0;i<L;i++){
     x[0]=g[i]+g[(i+1)%L];
     for(int t=0;;t++){
      if(max0[t]<=2&&*max_element(x.begin(),x.begin()+t+1)<=2){
       #pragma omp critical
       if(t>best){best=t;arg=i;}
       break;
      }
      if(t==T){
       #pragma omp atomic
       nof++;
       break;
      }
      const auto &b=base[t];
      y[0]=abs(int(b[(i-(t+1)%L+L)%L])-int(x[0]));
      for(int j=0;j<t;j++)y[j+1]=abs(int(x[j])-int(x[j+1]));
      y[t+1]=abs(int(x[t])-int(b[(i+2)%L]));
      x.swap(y);
     }
    }
   }
   auto it=find_if(max0.begin(),max0.end(),[](int m){return m<=2;});
   int s=0,mx=0,loc=1,kk=0;while(loc<=p)loc+=g[kk++%L];
   int pre=loc;for(int i=0;i<best+1;i++)pre+=g[(kk+i)%L];
   for(int i=0;i<best+2;i++)s+=g[i%L];
   for(int i=0;i<L;i++){mx=max(mx,s);s+=g[(i+best+2)%L]-g[i];}
   printf("bounds p=%d diameter=%d prefix=%d bound=%d\n",p,mx,pre,max(mx,pre));
   printf("%d %d bare=%td one-delete=%d arg=%d unlocked=%d horizon=%d\n",p,L,it-max0.begin(),best,arg,nof,T);fflush(stdout);
   if(p>=19)break;
 }
}
```
