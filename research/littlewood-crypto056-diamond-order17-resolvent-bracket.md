# 056: Maximum-diamond conjecture at order17: rigorous bracket 700..706

Scope: [000056-decoding-to-lwe](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000056-decoding-to-lwe) is cryptographic; manifest only inspected. Independent graph spectral certificate for the [published maximum-diamond conjecture](https://arxiv.org/abs/1906.04672), continuing [053](https://github.com/eliottcassidy2000/math/commit/82a4a55e49e167170fe08928865c4b081341719c) and [055](https://github.com/eliottcassidy2000/math/commit/32cf2cd1417a40dcaa513fc7742802e725ccdf2c).

At n17 the conjectured maximum K=700 is attained by deletion from Paley19: t=4, variance baseline C(17,2)/16=8.5 plus t²−t/2=14, total22.5 and K=700. The best general odd-order bound is 714 (not attainable); K even. I tightened the rigorous numerical bracket to 700≤Kmax≤706 by proving no signed Gram defect of cost≤12 can be singular.

## Reduction and exact test
Canonical parity Gram has G=15I+J−4H, H integral symmetric zero-diagonal. Define e=Σ(2h²−h). Then K=714−e/2. For K even, e is multiple of4, so 708,710,712,714 would require e≤12. Hence any such defect has at most 12 nonzero edges with weights 1,−1,2,−2 and costs 1,3,6,10. As in 053 matrix M=15I−4H is invertible (15/4 cannot be an integer matrix rational eigenvalue). Necessary singularity is sum over connected weighted components of
d(W)= [det(M_W+J)−det(M_W)]/det(M_W)−|W|/15 = −32/15
where the equality here applies to the SUM of d(W), not to each d(W) separately. The right side removes the isolate baseline 17/15.

Used the exact connected-component DP of 053, now with total budget12 and at most17 vertices. Complete connected-unweighted-support levels through11 as before; level12 has 29,503 types. Equitable refinement plus individualization preserves exact graph canonicality; all weights exhaustively assigned. Rational determinants use Bareiss, every contribution reduced by gcd, and possible sums retain only (cost,used vertices,sum). Results:
* decorated connected counts by cost0..12: 0, 1, 1, 4, 7, 21, 52, 150, 446, 1408, 4687, 16482, 60496;
* unique component contribution counts: 0, 1, 1, 4, 6, 16, 42, 115, 341, 1104, 3704, 13176, 48913;
* multiset DP state counts: 1, 1, 2, 6, 13, 33, 91, 249, 727, 2257, 7273, 24720, 87780.
None equals −32/15. Thus Kmax is in {700,702,704,706}, with no proof here distinguishing the four remaining candidates. This is a substantial finite tightening, not a conjecture proof.

## Additional general congruence
For n=4t+1 write m=n−2 and S_j=1^T H^j1. The same necessary singularity condition in Q₂ gives −2t m=S_1+4S_2/m+16S_3/m²+... (the series converges because H is integral and m odd). Since S_1=2Σh and S_2=Σ signed-degree² is even, reducing mod8 shows Σh≡t (mod4), hence e(H)≡t (mod4). Reducing mod16 gives Σh + (2/m)S_2 ≡−tm (mod8), where S_2 mod4 is the number of odd signed degrees mod4. This is a new named degree sieve beyond the scalar e congruence. It is necessary and can cheaply prune further sparse searches; it is not sufficient for singularity.

## Dictionary
This is the next 4t+1 hard rung of the hereditary ladder 054; its four remaining possibilities motivate a more aggressive PSD/eigenvalue-multiplicity sieve, not a claim of completion. Three old roots: odd-table common-sign CRT, marked component resolvent/Young boundary, and degree parity signatures. The peer's finite Moore witness enumeration is conceptually parallel; the actual diamond target here is the published conjecture, not Moore-57 itself.
