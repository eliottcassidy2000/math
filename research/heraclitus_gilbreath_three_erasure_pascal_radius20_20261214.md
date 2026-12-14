# The three-loss Pascal erasure center has exact radius 20

Extend [the one- and two-loss Hamming-center obstruction](https://github.com/eliottcassidy2000/math/blob/fdf752406efecb1eeff7ea32acafab155ae35566/research/gilbreath_fixed_pascal_erasure_hamming_center_53_lane_lower_bound_20261214.md) for the original 35-lane witness at prime 84,047. Allowing at most **three** old-lane losses increases the exact radius of the inverse-zeta mask family from 18 to **20**. Hence a fixed plan keeping all original 35 lanes requires **at least 55 total raw lanes** to retain 35 paid outputs under any three losses. This is a lower bound on that extension problem, not a 55-lane construction or a general bound on redesigned layouts. It is not about a transported-report error or the prime wall.

## Two disjoint 16-banks reduce the exact search

Write c_j for column j of inverse restricted zeta, and M for the 7,176 XORs of at most three distinct c_j, including zero. The earlier common-pivot argument gives the necessary condition: with r extra lanes, some U satisfies d(U,E)≤r for every E in M. Moreover |U|≤r and |U|≡r mod 2. We first solve the unconditional center problem; the optimal center below also meets these two requirements.

Let A=c_40, B=c_248. They are disjoint masks of size 16. The remaining bank T has addresses 185,187,313. For each F in {0}∪{c_j}, all four masks F, F+A, F+B, F+A+B (addition XOR) belong to M, even when an index repeats. The maximum of their four distances to a center is exactly
```
16 + |wt((U+F)|A)-8| + |wt((U+F)|B)-8| + wt((U+F)|T).
```
The two absolute values are independently maximized because A and B can be toggled separately. Thus after fixing the three T bits, each F gives a sum of two nonnegative functions, one on the 16 A bits and one on the 16 B bits, bounded by an explicit allowance. First discard an A or B assignment exceeding an allowance alone; then discard pairs exceeding a combined allowance. Check all 7,176 distances on the remaining pairs only. This is exact, not a random-center search.

At radius 19, the only T choices surviving the one-bank filter are {185,313}, {313}, {185}, and the empty set. The combined quartet filters retain 4,536, 3,367,060, 7,559,352 and 15,985,808 pairs respectively. Every pair fails a final distance test. No parity or weight restriction is imposed in this exclusion. The following **16 marks** give a center of radius 20:
```
58,106,120,170,184,185,248,251,253,296,312,505,507,508,510,511
```
There are 284 masks at distance 20, for example the triple of erased raw addresses {40,42,56}. The center is parity-compatible with r=20, but a legal raw-query layout need not realize it. This is why the obstruction closes the radius calculation without closing the insurance problem.

## Standalone C++ replay

Compile with a standard C++ compiler (for example `g++ -O3 replay.cpp -o replay`). Run `./replay 19` and `./replay 20`. The first must report NONE and the second prints the center above. The zeta columns and all allowed masks are rebuilt from the published 35 addresses.

```cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cstdlib>
using namespace std;
using U=uint64_t;
const int Q[]={40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511};
U c[35],row[35],A,B,T;
void setup(){
 for(int i=0;i<35;i++){
  row[i]=1ULL<<i;
  for(int j=0;j<i;j++)if((Q[i]&Q[j])==Q[j])row[i]^=row[j];
  for(int j=0;j<=i;j++)if((row[i]>>j)&1)c[j]|=1ULL<<i;
 }
 A=c[0];B=c[16];T=((1ULL<<35)-1)^(A|B);
 if((A&B)||__builtin_popcountll(A)!=16||__builtin_popcountll(B)!=16)abort();
}
int pc(U u){return __builtin_popcountll(u);}
vector<U> subs(U m){vector<U> r;for(U s=m;;s=(s-1)&m){r.push_back(s);if(!s)return r;}}
struct S{U u;array<unsigned char,36> d;};
vector<S> mk(U m){vector<S> a;for(U u:subs(m)){
 S x;x.u=u;for(int i=0;i<=35;i++)x.d[i]=abs(pc((u^((i==35?0:c[i])&m)))-8);a.push_back(x);
}return a;}
int main(int argc,char**argv){
 setup();if(argc!=2)abort();const int r=atoi(argv[1]);vector<U>E={0};
 for(int i=0;i<35;i++){E.push_back(c[i]);for(int j=0;j<i;j++){E.push_back(c[i]^c[j]);for(int k=0;k<j;k++)E.push_back(c[i]^c[j]^c[k]);}}
 const auto a=mk(A),b=mk(B);
 for(U t:subs(T)){
  array<int,36> h;
  for(int i=0;i<=35;i++)h[i]=r-16-pc((t^((i==35?0:c[i])&T)));
  vector<S> av,bv;for(const auto&x:a){bool ok=true;for(int i=0;i<36&&ok;i++)ok=x.d[i]<=h[i];if(ok)av.push_back(x);}
  for(const auto&x:b){bool ok=true;for(int i=0;i<36&&ok;i++)ok=x.d[i]<=h[i];if(ok)bv.push_back(x);}
  printf("t=%llu av=%zu bv=%zu\n",(unsigned long long)t,av.size(),bv.size());fflush(stdout);
  if(av.empty()||bv.empty())continue;
  vector<array<int,36>> highs; for(const auto& x:av){array<int,36> q;
   for(int i=0;i<36;i++)q[i]=h[i]-x.d[i];highs.push_back(q);}
  U total=0;
  for(size_t j=0;j<av.size();j++){
   const auto& x=av[j];const auto&q=highs[j];
   for(const auto& y:bv){
   bool ok=true;
   for(int i=0;i<36;i++)if(y.d[i]>q[i]){ok=false;break;}
   if(!ok)continue;total++;
   const U m=x.u|y.u|t;
   for(U e:E)if(pc(m^e)>r){ok=false;break;}
   if(ok){printf("YES %llu weight %d: ",(unsigned long long)m,pc(m));for(int i=0;i<35;i++)if(m>>i&1)printf("%d,",Q[i]);printf("\n");return 0;}
   }
  }
  printf("post-quartets = %llu\n",(unsigned long long)total);
 }puts("NONE");
}

```
