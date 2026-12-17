# How often four rounding holes merge: an exact CRT frequency

Fix a primitive equal-area Mondrian template with normalized axis coefficients U,V coprime, and distinct primes p,q outside UV and the tile-area support. Assign each prime to an axis and impose a positive minimum valuation there. Make each mark exact in turn by removing the next higher valuation. As in the [sharp four-hole example](https://github.com/eliottcassidy2000/math/blob/2d392a8f1d323657062fbc3854d17da24a12faf8/research/ramanujan-mondrian-two-prime-rounding-holes-superadditive.md), use both signs of a prescribed absolute normalized gap d. Here d is a unit at both marked primes and is varied, not chosen by the aspect optimization.

Let L=UV times the product of the weak prime powers. Fix d modulo L, then vary d=d0+Lw with w uniformly modulo pq. The two weak shorter-side phases modulo L are fixed and distinct. For each such d use one fine cyclic period of length Lpq, counting maximal four-hole runs in the ordered weak list after exactness deletes points.

**Exact distribution:** one four-hole run occurs in proportion 4/(pq), two in proportion 2/(pq), and none in proportion 1−6/(pq). Thus expected count is 8/(pq). Assume p,q≥5. This strengthens the [one-prime 2/p adjacency frequency](https://github.com/eliottcassidy2000/math/blob/7d671a9695639d1aa99a317edb56b9622b78b1df/research/mondrian-prime-frontier-adjacent-deletions-exact-crt-law.md), which keeps only the two-point runs.

**Independent phase shifts.** Let R_i,S_i be the early and late weak points in each coarse period. For a prime ell, write delta_ell for the index of the deleted S minus the index of the deleted R modulo ell. It is valid to use any integer lift of the coarse phases as the basis of this bi-infinite periodic list; sufficiently late indices give positive scale factors. When d increases by L, the smaller side stays fixed in this representation, and the larger side increases by L. A marked axis occurs as larger in exactly one sign. In that sign its scale shifts by exactly the same increment as one advance of the coarse period, so the deletion index shifts by −1. The other sign is unchanged. Thus each delta shifts by +1 or −1, and CRT makes the two delta values independently uniform when w runs through a full product period.

**Count.** Four holes starting at R_i require that on each sign p and q own one of its two positions. If p owns R offset u and S offset v, with u,v in {0,1}, the two deltas must be (v−u,u−v). For each compatible choice the actual start index i is unique modulo pq by CRT. Four holes starting at S_i require the R offsets to be 1,2, so the pairs become (v−u−1,u−v−1). The six distinct pairs for primes ≥5 are (0,0) and (−1,−1), each with two choices, and (1,−1),(−1,1),(0,−2),(−2,0), each with one. The choices with the same deltas have different CRT starts. There cannot be five holes because a single sign would have three consecutive deletions but each prime can account for at most one of them.

**More marks.** With m primes each larger than m, the analogous expected number of 2m-hole runs is exactly 2(m!)² divided by the product of the primes. For each choice of first sign, assign the m prime names bijectively to the m offsets on each sign. This prescribes one delta per prime and then one start residue. Independent shifts give probability one over the prime product. No two assignments count the same run: each of the m distinct marks can explain at most one of the m holes on each sign, so every ownership is unique in a full run. This computes the mean even when the phase classes with multiple runs have different multiplicities.

```python
from collections import Counter
from itertools import product
for p,q in [(5,7),(13,17),(67,41)]:
    patterns=Counter()
    for u,v in product(range(2),repeat=2):
        for e in (0,1):
            patterns[(v-u-e)%p,(u-v-e)%q]+=1
    assert Counter(patterns.values())=={1:4,2:2}
```

Scope: a conditional average over the prescribed-gap CRT fibers, not an assertion about the optimal gap at a given area. Compare the [Gilbreath exact switch-interval dual](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md): local legal lists must be matched across positions before forming a count. Here the prime labels form permutations at saturation, and changing d supplies exactly the independent phase shifts; the argument does not supply independently random primality lists.
