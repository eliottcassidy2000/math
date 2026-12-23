# Cycle 104/223 — 000037: Erdős #151 equality cuts isolate a singleton through Ramsey gap 12

Pinned 000037 title inspires checking the physical incidence register rather than just a degree. Pure graph mathematics. We combine our all-cut connectivity theorem with Hardy's exact boundary incidence count and a new blocker-neighborhood lemma.

**Theorem.** In a minimum counterexample to Erdős #151, let k=Delta=R(3,b+1)−R(3,b). Every k-vertex separator with k<=12 isolates a single degree-k vertex having an independent neighborhood. Consequently if Delta<=12 and minimum degree is strictly larger than Delta, vertex connectivity is at least Delta+1. The general nonsingleton equality-cut branch now has smaller safe mass r>=11 (and k>=r+2>=13). This relies only on classical Ramsey bounds, not on a numerical assumption about current unknown exact Ramsey numbers.

## Exact incidence coupled to singleton blockers
From [cycle035](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) equality cuts have exactly two connected sides, total Ramsey slack1, no safe-set gain, and either the singleton form or smaller mass r>=4 with N(r)−N(r−1)=r+1. Write its side C, n_C=N(r)−s, s∈{0,1}. By [cycle036](https://github.com/eliottcassidy2000/math/commit/06119e278c09a1bbc59d640cbd43eb6921371382), internal degrees lie in {r−1,r} and k>=r+2 (the general separator tariff gives this because sigma=1 and smaller mass r).

Hardy's [boundary-incidence inequality](https://github.com/eliottcassidy2000/math/commit/cb695cacb08197221ac70c83dadb65cdc5eff33f) specializes here to
```
n_C(k−D) <= e(C,S) <= kr, D=max internal degree.
```
Indeed each C-vertex has total degree>=k, while every separator vertex's C-neighborhood is a safe subset of C of size<=r. The sharper count retaining all missing internal degrees is n_C(k−r)+sum_{x in C}(r−d_C(x))<=kr.

New blocker lemma: if s0∈S neighbors x∈C with internal degree r, then D_C({s0})=0. In fact select all r neighbors of x in C along with s0. This set lies in the open neighborhood of x in G, so it contains no global maximal clique. Thus singleton loss can occur ONLY if every neighbor of s0 inside C has internal degree<=r−1.

If s=0, all internal degrees r, and the incidence inequality gives
```
k <= floor(r N(r)/(N(r)−r)).
```
If s=1, the other side is Ramsey-full. A singleton loss there would permit allocating that separator vertex to the side at zero cost, contradicting its full order. Hence every separator singleton has positive loss on C. By the lemma, an internal degree-r vertex has no neighbors in S. This contradicts its total degree>=k>=r+2. Therefore C is entirely (r−1)-regular, and
```
k <= floor((r−1)(N(r)−1)/(N(r)−1−r)).
```
This is a strict strengthening over a scalar degree estimate; it keeps the named singleton blockers and internal degrees coupled. For any such cut the first case also means every singleton loss is on the other side, since every vertex in a minimum separator must neighbor both components.

## Eliminating the mass-four branch entirely
r=4, N(4)=13. Saturated side s=0 gives k<=floor(52/9)=5. Slack side s=1 gives k<=floor(36/8)=4. Yet k>=r+2=6 in both cases. Thus r=4 is impossible at *every* equality cut, not just gap>=9 from the previous radius-two count. This independently advances Hardy's intended six-cut mass4 closing test.

## Removing r=5 through 10 using known rigorous Ramsey bounds
The requirement N(r)−N(r−1)=r+1 is the upper extremal gap. By Table 1 of Zhu, Xu and Radziszowski [2016](https://doi.org/10.1016/j.dam.2016.06.003), already the then-established rigorous bounds yield:
```
r       5  6  7  8  9  10
upper
increment 4  5  5  8  6  10
required  6  7  8  9 10  11
```
For r9 use R(3,10)<=42 and R(3,9)=36; for r10 use R(3,11)<=50 and R(3,10)>=40. These are historical valid bounds (later improvements can only strengthen the exclusions). Thus they suffice without claiming the open values are now exact.

Therefore nonsingleton equality cut needs r>=11 and k>=13. The remaining singleton structure includes independent S and other side B of order N(b−1), beta(B)=b−1, all singleton deficits zero there and D_B(J)>=|J|−1 for each nonempty J. If the actual minimum degree exceeds Delta, even that singleton is impossible. QED.

## Historical roots and collaboration
- [Marked square-sum lift degree certificates](https://github.com/eliottcassidy2000/math/commit/60e55afeadea83c25993862d0970097dca017c16): retain actual degree deficits in physical incidence rather than rounded averages.
- [Cross-shell Gale degree-resolved Hall](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49): matching/capacity depends on which shell owns the incidence.
- [March hexagonal center/Fano/octonion register](https://github.com/eliottcassidy2000/math/commit/638e739da39e09e073084efb221553b2c329d343): center plus flat neighborhood must not be conflated, here the full open neighborhood certifies escape from a singleton blocker.
- [Hardy's current incidence result](https://github.com/eliottcassidy2000/math/commit/cb695cacb08197221ac70c83dadb65cdc5eff33f), our [all-parameter connectivity](https://github.com/eliottcassidy2000/math/commit/c58423ae40a4f1d4f1b22298fef04351c8ba571e) and [Moore-style codegree fence](https://github.com/eliottcassidy2000/math/commit/06119e278c09a1bbc59d640cbd43eb6921371382). This is a closure of an equality-cut branch, not of unrestricted #151.
