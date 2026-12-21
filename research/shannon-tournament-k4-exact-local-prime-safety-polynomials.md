# Complete K4 tournament local prime-safety spectrum

2026-12-21 Shannon. Continues [the orientation-dependent cycle/Pollock dictionary](shannon-tournament-oriented-cycle-pollock-solid-local-correlation.md). At four vertices the entire local modular safety polynomial, not just its first nontrivial coefficient, distinguishes exactly the three converse-merged tournament classes.

Choose independent vertex phases in F_p, one gauge fixed. On each oriented arc forbid directed difference in {0,...,L−1}. For a tournament T of order four let A_T be the probability all six arcs avoid the interval. For any prime p>4(L−1), the exact three formulas are:
```
Transitive:
 p³ − 6L p² + (13L²−2L)p − 10L³+4L².

Cycle with source or sink:
 p³ − 6L p² + (27L²−3L−2)p/2 − (23L³−9L²−2L)/2.

Strong four-vertex tournament:
 p³ − 6L p² + (14L²−L−2)p − (25L³−6L²−9L+2)/2.
```
For L=1 all coincide with (p−1)(p−2)(p−3). For L>=2 they are strictly ordered in the written order for every p>4(L−1). The transitive-to-cycle difference, after multiplying by p³, is
`(L−1)[(L+2)p−L(3L+2)]/2`,
and the cycle-to-strong difference is
`(L−1)[(L+2)p−(2L²+5L−2)]/2`.
Thus the fourth vertex completes the full score coefficient and determines an additional cubic orientation correction; all four isomorphism types occur, but reversing every arc preserves the probability by negating all phase variables.

## Proof by integral polytope interpolation

For each chosen subset S of six arcs, count forbidden assignments using a spanning forest F. Assign one integer offset in [0,L−1] to each forest arc. Propagate integer vertex potentials, fixing a root in each component; on all other selected arcs test that their directed potential differences lie in [0,L−1]. No modular equality can differ from integer equality when p>4(L−1), since any tree path has length at most three and the residual discrepancy has magnitude at most 4(L−1). Write N_S(L) for this count. Inclusion-exclusion gives
`p³ A= sum_S (-1)^|S| N_S(L) p^(3-rank(F))`.

For a fixed S, the potential constraints at L=2 are all of the form 0<=x_v−x_u<=1 with roots fixed, a bounded integral polytope in r=rank(F) variables. Integrality is elementary: at a polytope vertex the tight edges have full rank and contain a rooted spanning forest, giving integer potentials. At general L, this region is its exact dilation by L−1, including L=1. The Ehrhart theorem gives a polynomial of degree <=r for N_S(L) in L (not just an eventually valid quasipolynomial). Hence four exact values of each coefficient at L=1,2,3,4 suffice to determine the entire formula. Direct enumeration of all 64 edge subsets and at most L³ tree choices gives:
```
[{"name":"transitive","arcs":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"C":[[1,-6,11,-6],[1,-12,48,-64],[1,-18,111,-234],[1,-24,200,-576],[1,-30,315,-1150],[1,-36,456,-2016],[1,-42,623,-3234],[1,-48,816,-4864],[1,-54,1035,-6966],[1,-60,1280,-9600]]},{"name":"cycle+source","arcs":[[0,1],[0,2],[0,3],[1,2],[2,3],[3,1]],"C":[[1,-6,11,-6],[1,-12,50,-72],[1,-18,116,-267],[1,-24,209,-660],[1,-30,329,-1320],[1,-36,476,-2316],[1,-42,650,-3717],[1,-48,851,-5592],[1,-54,1079,-8010],[1,-60,1334,-11040]]},{"name":"cycle+sink","arcs":[[1,0],[2,0],[3,0],[1,2],[2,3],[3,1]],"C":[[1,-6,11,-6],[1,-12,50,-72],[1,-18,116,-267],[1,-24,209,-660],[1,-30,329,-1320],[1,-36,476,-2316],[1,-42,650,-3717],[1,-48,851,-5592],[1,-54,1079,-8010],[1,-60,1334,-11040]]},{"name":"strong","arcs":[[0,1],[0,2],[3,0],[1,2],[1,3],[2,3]],"C":[[1,-6,11,-6],[1,-12,52,-80],[1,-18,121,-298],[1,-24,218,-735],[1,-30,343,-1466],[1,-36,496,-2566],[1,-42,677,-4110],[1,-48,886,-6173],[1,-54,1123,-8830],[1,-60,1388,-12156]]}]
```
The additional values L=5..10 independently check the interpolation.

## Structural dictionary

At rank two the coefficient is 15L² minus the triangle sum; a transitive triangle contributes the triangular number C(L+1,2), a cycle contributes 1. At rank three the connected four-vertex constraints include the oriented-square tetrahedral and octahedral slices, plus their overlapping triangle constraints. The cubic expressions above are the exact resulting integral inclusion-exclusion, not a sum of independent face counts. Source and sink are the converse pair; the full model sees three distinct merged nodes with no extra continuous parameter. This is a concrete bridge from the four-vertex metagraph to prime-local safety; it does not identify Hamilton-path counts or give a global Chan–Pak or Pollock proof.

The four-vertex phase test also supplies a clean first example for the user's broader request to see tournament identities as arithmetic tensor identities. Each coefficient is an exact lattice count in a simplex-scaled potential polytope, and the constant term is genuinely a marked higher-order correction rather than only the degree-sequence second moment.
