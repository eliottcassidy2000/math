# Four billion chronological phases of the bare Rule 30 tournament

All vertices **0 through 76** are intrinsic in the infinite one-vertex Rule 30 tournament, and so is the chronological clock modulo **2^32 = 4,294,967,296**. This follows the [mod-131,072 certificate](euclid_rule30_bare_tower_mod131072_20261211.md). [Shannon's independent positive-hit equivalence method](https://github.com/eliottcassidy2000/math/commit/dd1ee4c89ef338fa852ecb752ac2e5cc77acc303) also exploits the seeded support boundary. Here finite in-degree against jointly marked classes allows a sparse replay rather than a stored full orbit.

## Early-window finite in-degree rule

Suppose modulo P is known, and A is the set of additional anchors recovered since that modulus was proved. For a target i<P and an early time t0, let C consist of the vertices with chronological phase t0 mod P and the same spoke pattern from the anchors A as at time t0. The definition may disagree with the chronological code on finitely many vertices, which does not affect any finite-degree test.

If the column bit B_t(i) is 1 at every time t of that code, vertex i has only finitely many in-neighbors in C. If also 2t0<i+P, every competing vertex i+kP (k>=1) has B_(t0)(i+kP)=0, by the physical support bound. Pure periodicity allows that disagreement to be replayed infinitely often inside C. Thus every competitor has infinite in-degree in C; i is the unique finite one in its coarse residue. A round can certify multiple anchors at once, but it only uses anchors already certified in the previous rounds.

To decide the all-ones condition, iterate the finite right register through one exact return, storing only rows with t mod P below 1024. There is no need to retain later phases in each coarse residue block. Once every vertex through a given width is anchored, the whole bank reads its period injectively, since the finite register is a permutation and returns first at that period.

## Exact output

1. Starting at P=131072, recover labels 43–50. With anchors initially empty above 42, the first pass recovers 44,45,46,47,50 at times 22,27,23,25,29. The next pass recovers 43,48,49 at 22,33,48. The period of the full bank through 50 is 1048576.
2. Starting at P=1048576, scan through address 63. The full right bank searched has period 67108864. The first pass recovers 52,53,56,57 at times 28,29,88,375. The next recovers 51,54,55,59,61,62 at 26,29,28,39,49,39; the third recovers 58 and 60 at 29 and 30. This identifies **all** vertices through 62. Its smaller prefix (addresses 0–62) returns at period 33554432; rerun at width 63 rather than 64 to check that independently.
3. Starting at P=33554432, the first pass recovers 65,67,68 at times 33,135,310. The next recovers 63,64,66,71 at 33,34,33,73. The third recovers 69,70 at 37,35. The complete bank through 71 has first return 1073741824.

4. Starting at P=1073741824, the first pass recovers 73,75,76 at times 39,42,46. The second recovers 72,74 at times 36,37. The complete bank through 76 has first return 4294967296. This uses only 4,096 retained 128-bit rows: 1,024 early representatives in each of four coarse blocks.

This does not prove an unbounded bootstrap or rigidity. It isolates the remaining obligation: either certify arbitrarily large clocks with this type of early in-degree witness, or find and bypass a true obstruction to the refinement.

## Sparse replay (C++17)

Compile with `g++ -O3`. Arguments are coarse P, iteration cap, first and last target address, and early-window size. Example runs: `131072 1048576 43 50 1024`, `1048576 67108864 51 63 1024`, `1048576 33554432 51 62 1024`, `33554432 1073741824 63 71 1024`, and `1073741824 4294967296 72 76 1024`. The early window is below P and before any competitor can appear.

```cpp
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
using namespace std; using U=__uint128_t;
static int bit(U v,int i){return (v>>i)&1;}
int main(int ac,char**av){
 if(ac!=6)return 2;
 uint64_t P=strtoull(av[1],0,10),cap=strtoull(av[2],0,10),S=strtoull(av[5],0,10);
 int lo=atoi(av[3]), hi=atoi(av[4]);if(S>=P||hi>=126||lo>=P||hi>=P||2*S>lo+P)return 3;
 U m=(U(1)<<(hi+1))-1,x=1;vector<vector<U>> R(S);
 uint64_t t=0;
 do{if((t&(P-1))<S)R[t&(P-1)].push_back(x);x=(x^((x<<1)|(x<<2)))&m;t++;if(t>cap)return 4;}while(x!=1||(t&(P-1)));
 printf("q %llu, window %llu\n",(unsigned long long)t,(unsigned long long)S);
 U A=0;
 for(int k=0;;k++){
  U add=0;printf("round %d:",k);
  for(int i=lo;i<=hi;i++)if(!bit(A,i)){
   for(unsigned tt=0;tt<S;tt++){
    auto &v=R[tt];if(!bit(v[0],i))continue;
    U mark=v[0]&A;bool good=true;
    for(U w:v)if((w&A)==mark&&!bit(w,i)){good=false;break;}
    if(good){add|=U(1)<<i;printf(" %d(t%u)",i,tt);break;}
   }
  }
  puts("");fflush(stdout);
  if(!add)break;A|=add;
 }
}
```
