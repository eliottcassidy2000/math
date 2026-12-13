# Opposite Gilbreath staircases: a sharp finite slope and a real turn exception

**Status:** exact geometric reduction and finite exact census through all primes below 200,000,000; an unconditional counterexample family for deleting the consecutiveness hypothesis. The infinite prime slope and Gilbreath remain open.

Let (a_i=(p_{i+3}-p_{i+2})/2), with (p_1=2) and (i=0) at (3\to5). Let (x(t,i)=(D^t a)_i), where (D) is adjacent absolute difference. Orange means (x\ge2). The half-gap wall (i=0) must be binary for Gilbreath. Coordinates ((i,j)=(i,i+t)) name the top endpoints; ((2i+t,t)) are the symmetric midpoint/depth coordinates. In the pictured left-aligned chart, the two slopes below are statements about the index (i), not about Euclidean angle in arbitrary plotting coordinates or the magnitude of the prime.

## Two opposite staircases, and where they differ

Backtrace an orange cell by always following its strictly larger parent. That parent is itself orange. The chosen source (s) lies in ([i,i+t]), and its height minus the current height is the sum of the discarded sibling heights. Thus the owner is a unique marked index, not a choice of a visually plausible top cell. This is the exact version of the two-sided toll mechanism in [Hadamard’s parity relaxation](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125).

If source (s) has last orange descendant at depth (L_s), its entire forward staircase
[
 C(s,L_s)=\{(t,i):0\le t\le L_s, s-t\le i\le s\}
]
covers those descendants. In the range below its left corner stays in the array. The whole cover lies inside the opposite wedge (i\ge3t) if (s\ge4L_s). This is sufficient but stronger than the actual color bound (i\ge3t); the two are not equivalent. A source whose owned-orange set first becomes empty in a whole row can never return, since every later orange descendant requires an orange parent with the same source.

**Exact census.** 123,742,893 orange cells occur in the half-gap triangle of primes below 200,000,000. Its first all-binary row is (t=238) (the prime triangle has an extra initial row). Every orange cell has (3t\le i), with equality exactly at ((7,21)) and ((8,24)), both of height 2. For the full causal-source covers, the sharp slope on this scan is only (t\le2i/5): (max t/s=8/28=2/7), and the extrapolated corner of that source’s full staircase is ((8,20)). In fact exactly **one** orange cell violates (s\ge4t), namely ((8,24)). Its owner is (s=28), the gap (113\to127) of half-height 7. The backward routes from the two equality cells are respectively RRRRRRR and LLLLRRRR, with R selecting the parent at index (i+1); both end at source 28. In the latter case the cell at ((8,20)) is not orange; the full cone makes a false extension. The exact smaller cover uses (C(28,7)) and one additional cell ((8,24)). The source has no owned orange cell in row 9 at any reachable index, so its lifetime 8 is certified also in the infinite triangle, not just in the displayed rectangle. More generally all (s) with (s+238) within the sieved top row have their lifetimes certified for the infinite triangle by retirement in row 238 or earlier. The image motivating the test matches all 7,950 sampled cell colors (505 orange), agreeing with the [existing photo decoder](https://github.com/eliottcassidy2000/math/blob/7237a27337a0062c2c670a74bf1c57c340023e48/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-PHOTO-INVERSE.md).

A clean next target is to prove (4L_s\le s) for all sufficiently large sources and check the finitely many exceptional truncated corners in (3t\le i); even a proof with (L_s<s) instead would protect the wall (together with checks on exceptions). The finite slope does not justify either asymptotic claim.

## Why all residue wheels plus a sublinear height cap do not suffice

For every sufficiently large (m=2^k), select (m+2) distinct increasing primes in ([X,2X]), with (X=10m\log m), all 1 modulo 4. Choose the first two in classes 1 and 5 modulo 8 respectively, then take successive primes in class 1 modulo 4 for the middle and choose the last one in the same class modulo 8 as the penultimate prime. The classical fixed-modulus prime number theorem with a de la Vallée Poussin error term (see the [prime number theorem in progressions](https://djvu.online/file/Rh8B8jEVpxFgk), ch. 4) supplies enough middle primes and a bound (H=O(X\exp(-c\sqrt{\log X}))=o(m)) on every selected gap: apply the error term at the two ends of an interval of that length with a slightly smaller exponential constant. Thus the span is (O(m\log m)).

Every raw gap is a multiple of 4. The sequence (b) of raw gaps divided by 4 has endpoint parities 1 and 0. Since modulo 2 absolute difference is linear, Lucas’s rule at depth (m) reads exactly the two endpoints, so (D^m b) has an odd apex. The half-gap apex is (2D^m b\ge2). The offsets are admissible for **every** prime modulus: for (q\le m+2), the actual prime locations (all above (X)) avoid 0, and for (q>m+2) there are too few locations to cover all classes. Their parity sheet and cap are not the issue. They are **not a consecutive-prime block**, and this does not contradict Gilbreath. In particular a transfer from an admissible marked endpoint board to all actual consecutive blocks must use the omitted-prime restriction, not merely primality of the named vertices, the wheel, and a sublinear cap. Compare the separate [zero/shallow-block inverse theorem](https://arxiv.org/html/2607.08712v1#S1.SS4).

## Three transfers and the lost marks

* [October’s prefix record staircase](https://github.com/eliottcassidy2000/math/blob/7237a27337a0062c2c670a74bf1c57c340023e48/05-knowledge/results/gilbreath_depth_corrections_20261019.md) tracked the first defective column in each row. Turning that into the linear envelope (i\ge3t) asks for a geometric margin, while marking the source exposes the hidden turn exception.
* [July’s figurate two axes](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) separates coning from adding a polygonal side. Here a single source cone adds a row of length (t+1) and has triangular area, but padding to the opposite wedge uses an inequality on the location of the legs, not area.
* [August’s Rule 30 odometer](https://github.com/eliottcassidy2000/math/blob/7237a27337a0062c2c670a74bf1c57c340023e48/01-canon/theorems/THM-3458-rule30-right-edge-2-adic-odometer-and-moving-observer-boundary.md) shows why a growing observation address must remain marked. Here each row induces the transitive tournament obtained by ranking its columns by (height, index); its marked adjacent arc directions select the signed incidence rows and propagate each source index. Forget the marks and all these tournaments of a given order become identical. The Collatz comparison is between **address plus budget** ledgers: the L/R word here reads a particular physical cone and the cumulative loss is a sum of sibling heights. It is not a Collatz valuation clock, and this argument transfers no drift or termination theorem.

## Replay

Compile and run with `g++ -O3 -std=c++17 cover.cpp -o cover && ./cover`. A sieve supplies the actual consecutive primes. Counts come from a scalar integral recurrence, with the owner carried forward only from the numerically larger parent (ties produce zero).

```cpp
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>
int main(){
  constexpr int N=200000000;
  std::vector<bool> p(N+1,true); p[0]=p[1]=false;
  for(int j=2;j*j<=N;j++) if(p[j]) for(int k=j*j;k<=N;k+=j)p[k]=false;
  std::vector<int> a;int prev=3; for(int j=5;j<=N;j+=2) if(p[j]) {a.push_back((j-prev)/2);prev=j;}
  std::vector<int> owner(a.size());for(int i=0;i<(int)a.size();i++) owner[i]=i;
  long long bad=0, eq=0;int mt=0,ms=1,mi=0;
  int bn=0,bd=1,br=0,bi=0,bh=0,last=-1;long orange=0;
  
  for(int t=0;!a.empty();t++){
    int row=0;
    for(int i=0;i<(int)a.size();i++) if(a[i]>=2){
      assert(i>0);row++;orange++;int s=owner[i];assert(i<=s&&s<=i+t);if(s<4*t){if(bad<10)printf("owner failure %d %d %d %d\n",t,i,s,a[i]);bad++;}if(s==4*t)eq++;if(1LL*t*ms>1LL*mt*s){mt=t;ms=s;mi=i;}
      if(1LL*t*bd>1LL*bn*i){bn=t;bd=i;br=t;bi=i;bh=a[i];}
      if(3LL*t==i)printf("outer equality %d %d %d\n",t,i,a[i]); assert(3LL*t<=i);
    }
    if(!row){printf("first binary row %d, last %d, final prime %d, orange %ld; max t/i %d/%d height %d\n",t,last,prev,orange,br,bi,bh);printf("owner bad %lld equality %lld ratio %d/%d at %d\n",bad,eq,mt,ms,mi);return 0;}
    last=t;
    for(int i=0;i+1<(int)a.size();i++) {if(a[i]<a[i+1])owner[i]=owner[i+1];a[i]=std::abs(a[i]-a[i+1]);}
    a.pop_back();owner.pop_back();
  }
}
```
