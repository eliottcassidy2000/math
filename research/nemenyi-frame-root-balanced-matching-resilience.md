# Frame-root matching resilience: 28 guaranteed, 32 obstructs

Return to matching geometry (circular pass 154). The [135×120 E8 frame-root incidence graph](nemenyi-e8-frame-root-incidence-two-moore-shadows.md) has degrees 64 and72 and second singular value √48. Delete any 15 frame vertices so both shores have size120. Even after removing any additional edges with at most 28 removals incident to each remaining vertex, a perfect matching exists. At 32 removals per vertex there is an explicit counterexample. This is a 28–32 local resilience bracket for the finite incidence graph, not a degree-57 Moore graph existence result.

## Lower bound

If Hall fails, choose root set S of size a and frame set T of size b=121−a with no surviving edges between them. They are subsets of the original 120 roots and 135 frames. All original S–T edges must have been removed; if at most t removals per vertex, e(S,T)≤t min(a,b).

Use the full incidence singular value calculation, projecting characteristic vectors orthogonally to constants:
[
e(S,T)\ge \frac{8ab}{15}-
\sqrt{\frac{2a(120-a)b(135-b)}{675}}.
]
For each integer 1≤a≤120, b=121−a, this is strictly greater than 28 min(a,b). The exact integer replay is
```python
for a in range(1,121):
    b=121-a
    s=8*a*b-420*min(a,b)
    assert s>0
    assert 3*s*s>2*a*(120-a)*b*(135-b)
```
This proves Hall survives all t≤28, for **every** fifteen-frame deletion. At t=29 the same singular-value test excludes all Hall cuts except the two balanced sizes (a,b)=(60,61),(61,60), verified by replacing 420 with 435 in the same inequalities (the two failures are exactly those pairs).

## Explicit upper witness

Use hyperbolic byte coordinates as in [the frame-read budget](nemenyi-frame-root-fixed-adaptive-read-budgets.md). Fix isotropic d=1. Let S contain the 56 anisotropic a with B(a,d)=0 plus the five anisotropic labels 91,155,43,171,46. Let T contain the 64 isotropic c with B(c,d)=1 except four labels 10,15,59,62. Then a=61, b=60. All four excluded frames are exactly the common neighbors of the five extra roots within the 64-frame shore. The original S–T edge degrees are:
- root vertices: 8 degree28,40 degree30,13 degree32;
- frame vertices: 8 degree29,16 degree30,24 degree31,12 degree32.

Choose any 60 further frame vertices disjoint from T, giving 120 retained (delete the other15). Remove precisely S–T edges. Every retained vertex loses at most32 edges, but S has at most60 possible neighbors, violating Hall. Exact replay:
```python
from collections import Counter
def q(x): return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,8,2))%2
def B(x,y): return ((((x&85)<<1)|((x&170)>>1))&y).bit_count()%2
roots=[x for x in range(1,256) if q(x)]
frames=[x for x in range(1,256) if not q(x)]
S=[a for a in roots if not B(a,1)]+[91,155,43,171,46]
T=[c for c in frames if B(c,1) and c not in [10,15,59,62]]
assert len(set(S))==61 and len(T)==60
assert Counter(sum(B(a,c) for c in T) for a in S)=={28:8,30:40,32:13}
assert Counter(sum(B(a,c) for a in S) for c in T)=={29:8,30:16,31:24,32:12}
```
Thus the exact guaranteed local threshold is between 28 and31 inclusive; 29–31 are open here. This is distinct from the unpunctured graph's simpler Hall matching by biregularity.

Earlier pass 154 established divisible-hole projective line coupling. Three new archive bridges: [holonomy Hall branch split](https://github.com/eliottcassidy2000/math/commit/aa817b51b5ed1dea640e60706ac2a4ec4327d904), [Moore matching transport harmonic defect](https://github.com/eliottcassidy2000/math/commit/034db8c9ad991f32be8b50aa2f9806d8997fbdd5), [Pollock resultant matching content](https://github.com/eliottcassidy2000/math/commit/750ccf778d26a190b4e5989faea17602a4a63286). The numerical 28 echoes the degree57 completion frontier, but this proof is for the actual elliptic lattice incidence.
