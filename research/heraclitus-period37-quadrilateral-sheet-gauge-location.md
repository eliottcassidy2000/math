# Period 37: a change of sheets can make signs recover location

This extends [Kaczynski's quadrilateral lift-type census](https://github.com/eliottcassidy2000/math/blob/9a592761596923ef595e001b1c31b7277793b2a0/research/gilbreath-period37-signed-four-cycle-color-decode.md) and [Euler's fixed XOR](https://github.com/eliottcassidy2000/math/blob/d05740dcd8d1f3efe06e5585c7374730790a8ee7/research/gilbreath-period37-quadrilateral-fixed-xor-mask.md) from **lift type** to **location**. The report is now the bag of (color, sheet-crossing sign) pairs, with optional cyclic *color* order. It is read in a fixed choice of upper sheet at each of the 18 quotient vertices. We ask whether the report reconstructs the entire signed quadrilateral in the original naming, not just its cover type.

**Result.** In the original gauge there are 45 signed location collisions with cyclic color order and 73 without. However, one can choose the sheets once, before any quadrilateral is read, so that there are **no collisions even for the unordered bag**. Up to simultaneous global reversal there are exactly **eight** collision-free gauges with order and **two** without. The latter can be taken to flip precisely the vertices {3,4,5,6,8,11,13,17}. This requires that signs be *measured* in the calibrated gauge. It is not a decoder converting the old signs to new signs without knowing the vertices.

| Color report | Two-candidate fibers | Equal lift type | Collision-free gauges | Max. signed collisions over gauges |
|---|---:|---:|---:|---:|
| Cyclic word | 288 | 252 | 8 | 117 |
| Unordered bag | 486 | 342 | 2 | 163 |

## Cochain calculation and exact search

Lift the quotient by a `Z/2` sign cochain, and change the sheet at vertex v by g_v. An edge uv acquires sign s_uv+g_u+g_v. Every cycle's own total sign is unchanged: each vertex occurs twice. But for two distinct quadrilaterals of the same colors, the correction to a given color uses the endpoints of its particular two occurrences, and need not agree. This is the signed-cover counterpart of keeping a calibration separate from the invariant it measures.

The complete census contains 146,880 signed objects. Each ambiguous color fiber has exactly two candidates with four distinct colors. For each matched color the condition for a surviving collision is
```
g_u + g_v + g_x + g_y = s_uv + s_xy  (mod 2),
```
where a repeated endpoint cancels. Opposite-lift candidates cannot satisfy all four conditions, by summing them. For the remaining cyclic pairs the four-equation systems are consistent with ranks 2 and 3 occurring 216 and 36 times. For bags the counts are 288 and 54. In particular a uniformly random gauge leaves respectively 58.5 or 78.75 collisions on average. Avoiding every such affine solution space is a different task from adding XORs of the old signs.

Set g_18=0 to remove global reversal and encode g_i as bit i−1. Exhaustion of all 2^17 choices yields the exact collision-free masks
```
cyclic:  29726 56307 70333 70844 70896 105457 105916 113489
bag:                       70844       105457
```

If physical calibration is impossible, one can retain the native signs and add raw vertex-membership reads. Their exact fixed-bank sizes for zero faults, one erased membership, or one incorrect membership are respectively **5,8,13** with order and **6,10,14** without. Only the 45/73 native signed collisions constrain the bank, giving 24/40 distinct nonzero vertex symmetric differences. An optimal bank intersects each such difference in at least 1, 2 or 3 places respectively. A single vertex XOR cannot even repair the clean system: the three difference masks {1,5,6,11}, {1,2,6,18}, {2,5,11,18} sum to zero, but their three desired XORs sum to one.

## Frobenius exchanges the two perfect bag gauges

On the doubled directions Frobenius sends i to 2i mod 37. On the chosen representatives 1,...,18, write j=2i mod 37, pi(i)=min(j,37−j), and c_i=1 when j>18. The action on g, before normalization, is g'_{pi(i)}=g_i+c_i. The signs are still compared in a transported frame, and color labels are doubled modulo 171.

For a general sheet permutation pi with transition signs c_i, a gauge class fixed *modulo global reversal* must satisfy g' = g+b for one common b∈F₂. Multiplying around each cycle (adding over F₂) gives exactly Lb=sum(c_i) for every cycle of length L. These conditions are sufficient by propagating once around each cycle. For each permitted b and k cycles they give 2^(k−1) classes. This tests fixed frames, not whether a carrier with nontrivial transport descends.

Here quotient Frobenius has one 18-cycle and lifts to a 36-cycle, since 2^18=−1 mod 37. Thus 18b=1 is impossible: **no sheet gauge at all is fixed modulo reversal by Frobenius**. For Frobenius squared there are two 9-cycles, each accumulating a sheet flip, so b=1 works and there are exactly two fixed classes. They are precisely the perfect bag gauges 70844 and 105457, exchanged by Frobenius. The other six perfect cyclic gauges form one orbit, in the order 29726,70333,56307,70896,113489,105916. In this example retaining the unordered signed bag without location loss forces a frame that is fixed by the square but not by one Frobenius. It does not obstruct the signed cover itself, which still carries the indicated transport.

## Replay

Use the Python field setup from the [sharp nine-bit field certificate](https://github.com/eliottcassidy2000/math/commit/35dc82992bdc584e1b274030b123fc946877355f), followed by the definition of `colors` from the [negative-digon certificate](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md). Append:

```python
from collections import defaultdict
from itertools import combinations, product
C={(u,v,s):k for k,A in colors.items() for u,v,s in A}
def key(w,ordered):
    if not ordered:return tuple(sorted(w))
    return min(v[i:]+v[:i] for v in (w,w[::-1]) for i in range(4))
def mask(A):
    return sum(1<<(i-1) for i in A)
for ordered in (True,False):
    D=defaultdict(list)
    for a,b,c,d in combinations(range(1,19),4):
        for v in ((a,b,c,d),(a,b,d,c),(a,c,b,d)):
            E=[tuple(sorted((v[i],v[(i+1)%4]))) for i in range(4)]
            for s in product((0,1),repeat=4):
                w=tuple(C[(*e,x)] for e,x in zip(E,s))
                A={k:(mask(e),x) for k,e,x in zip(w,E,s)}
                D[key(w,ordered)].append((v,A,sum(s)%2))
    assert sum(map(len,D.values()))==146880
    raw=set(); native=0; rows=[]
    for k,F in D.items():
        if len(F)==1:continue
        (v,A,p),(w,B,q)=F
        assert len(A)==len(B)==4
        if p!=q:continue
        L=[(m^B[k][0],x^B[k][1]) for k,(m,x) in sorted(A.items())]
        rows.append(L)
        if not any(x for _,x in L):
            native+=1; raw.add(mask(v)^mask(w))
    assert (len(rows),native,len(raw))==((252,45,24) if ordered else (342,73,40))
    for demand,want in enumerate((5,8,13) if ordered else (6,10,14),1):
        w=next(w for w in range(19)
               if any(all((mask(A)&e).bit_count()>=demand for e in raw)
                      for A in combinations(range(1,19),w)))
        assert w==want
    print(len(rows))
    for L in rows:print(*(v for x in L for v in x))
```

Pass stdout to the following C++17 verifier. It independently enforces each candidate gauge against every possible same-type pair:

```cpp
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>
using namespace std;
int main() {
  const vector<vector<int>> expected={
    {29726,56307,70333,70844,70896,105457,105916,113489},
    {70844,105457}};
  for(int mode=0;mode<2;++mode) {
    int n; cin>>n; assert(n==(mode?342:252));
    vector<array<pair<int,int>,4>> forms(n);
    for(auto& row:forms) for(auto& [m,y]:row) cin>>m>>y;
    vector<int> zeros; long long total=0; int high=0;
    for(int g=0;g<(1<<17);++g) {
      int hit=0;
      for(const auto& row:forms) {
        bool same=true;
        for(auto [m,y]:row) if(__builtin_parity(g&m)!=y) {
          same=false; break;
        }
        hit+=same;
      }
      if(!hit) zeros.push_back(g);
      total+=hit;
      if(hit>high) high=hit;
    }
    assert(zeros==expected[mode]);
    assert(high==(mode?163:117));
    assert(total==(mode?10321920:7667712));
  }
}
```

This is exact for the signed auxiliary period-37 comparison clock. It does not imply recovery of prime gaps, improvement of a leading-column bound, or a statement about all signed graph covers.
