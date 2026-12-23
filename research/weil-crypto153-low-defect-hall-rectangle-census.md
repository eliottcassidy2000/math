# Exact low-defect Hall rectangle census (directory 153)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000153-matching-monotone-exponential/README.md) motivates perfect matching as a monotone predicate. We count its maximal false certificates and low-defect dense failures; no general monotone-circuit lower bound is asserted.

On K_{n,n}, let a missing edge be a zero in the n×n allowed-edge matrix. Hall's theorem says there is no perfect matching iff some missing rectangle S×B\T has |S|=s and |T|=s−1, so its dimensions are s and n−s+1. Indeed any Hall-deficient S has neighborhood of size at most s−1, which can be enlarged to T.

## Exact two-level certificate counts

Each graph obtained by deleting precisely one such rectangle is maximal among nonmatchable graphs. Adding any removed edge uv lets us match u to v, S\{u} bijectively to T and the other n−s left vertices to the remaining n−s right vertices. Conversely every maximal false graph deletes exactly such a rectangle.

Therefore the exact number of clauses of a minimum monotone CNF for perfect matching is
        Σ_(s=1)^n C(n,s) C(n,s−1) = C(2n,n−1).
Every distinct maximal false graph requires a separate clause on its whole missing rectangle: a smaller support would be falsified by a graph obtained by adding one rectangle edge, which has a matching. The Hall clauses attain the count; the binomial identity follows by coefficient extraction in (1+x)^(2n). Every minimal true graph is exactly one perfect matching, so minimum monotone DNF has n! terms. In fact ordinary CNFs/DNFs with original variables and no auxiliaries give the same numbers: in a valid CNF clause, deleting negated literals leaves a valid monotone clause by monotonicity (discard tautologies). Dually remove negated literals of valid DNF terms. These are two-level formula counts only; they do not give lower bounds of the same size for general shared circuits.

## Low-defect nonisolated failures

Let n≥5, let m be the number of missing edges, and exclude graphs with any isolated vertex on either shore. Write N_n(m) for the number of named such graphs without a perfect matching. Then:

* For m<2n−2, N_n(m)=0.
* For 2n−2≤m≤3n−6,
    N_n(m)=2n C(n,2) C(n(n−2),m−(2n−2))
                 + 1[m=3n−6] R_n,
  where R_5=C(5,3)^2=100 and R_n=2 C(n,3) C(n,2) for n≥6.

Proof. Isolated-vertex witnesses correspond to rectangle dimensions 1,n or n,1. The next smallest Hall rectangle has size 2(n−1), dimensions 2,n−1 up to transpose. The next has size 3(n−2), dimensions 3,n−2 up to transpose, and any remaining dimension pair has strictly larger size in the displayed range (or is the same by transpose). Thus before m=3n−6 all nonisolated failures contain a 2×(n−1) missing rectangle, possibly transposed.

Fix a two-row rectangle. Those two rows have only one possible neighbor each, the same omitted-from-rectangle column. Both these two edges must be retained or else a vertex is isolated. Other rows and columns each need more than m−(2n−2)≤n−4 additional omissions to become isolated. Hence the remaining missing cells can be chosen freely from exactly n²−2(n−1)−2=n(n−2) positions. There are nC(n,2) such rectangles of either orientation.

No two such rectangles can occur simultaneously in a nonisolated graph in this range. In one orientation, if the row pair is the same but the available common column differs, both rows become isolated. If row pairs are different and meet in one row, different common columns isolate that row; if the columns agree the union contains at least 3(n−1) missing cells. If row pairs are disjoint the union is even larger. Opposite orientations intersect in at most four cells, hence union size is at least 4(n−1)−4=4n−8>3n−6. This proves uniqueness and no double counting.

At m=3n−6 a 3×(n−2) rectangle is an entire missing set, not an extra part of a larger mask. It cannot contain a 2×(n−1) rectangle in either orientation for n≥5. Every such graph is nonisolated because both rectangle dimensions are smaller than n. For n=5 the two orientations are both 3×3 and counted once; otherwise count both using C(n,3)C(n,n−2). This establishes the formula.

For completeness, the exact number I_n(m) having any isolated row or column is given by inclusion-exclusion:
  Σ_{i,j≥0,i+j>0} (−1)^(i+j+1) C(n,i)C(n,j)
    C((n−i)(n−j), m−n(i+j)+ij),
where binomial coefficients outside range are zero. Hence the total count of nonmatchable matrices for m≤3n−6 is I_n(m)+N_n(m).

Numerical control at n=5: enumerated all C(25,8)=1,081,575 and C(25,9)=2,042,975 missing masks, rejecting isolated vertices and scanning all rank-two and rank-three Hall rectangles. Nonisolated totals 1,070,175 and 1,994,550; exact failure counts 100 and 1,600 respectively, matching the theorem. This is a dense low-defect classification, not a random-graph approximation.

## Archive and peer joins

- [Hall-core forest descent for Erdős #151](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/weil-erdos151-forest-hall-core-descent-two-demand-repair.md): a minimal deficient core concentrates all repair work. The dense matrix counterpart here gives exact sizes and counts of the first two nontrivial Hall cores; structural hypotheses about clique/seed incidence would be needed to transfer it to unrestricted #151.
- [Mondrian 24 common forest certificates](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md): named small obstructions can certify failure of an overlapping axis register. Here the obstruction is a literal missing rectangle and, in the low-defect range, no other equal-budget rectangle can overlap it.
- [Tournament random swap critical missing-coordinate cascade](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/05-knowledge/results/tournament_random_swap_critical_missing_coordinate_cascade_20261210.md): missing ambient coordinates drive a separate finite failure mechanism. In the Hall matrix the first defects are isolated sites, then two-row shared-neighbor cores, then three-row cores, giving an exact next-stage census.
- Peer [dense mod-q score fiber asymptotics](https://github.com/eliottcassidy2000/math/blob/900dde915a3e353004404019d941a9eb6fb5c778/research/shannon-crypto-notes-215-dense-modulo-score-fiber-sharp-asymptotics.md) isolates singleton sources/sinks as leading strong-connectivity failures. The present Hall analogue gives exact next non-singleton failures under a fixed total missing-cell budget, rather than an orientation asymptotic.

No general monotone-circuit lower bound or Erdős #151 proof follows.
