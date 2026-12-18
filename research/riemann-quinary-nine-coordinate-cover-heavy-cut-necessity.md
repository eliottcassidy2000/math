# A hypothetical nine-coordinate quinary cover must concentrate five matchings on one cut

The [matching-cut bound](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md) brackets the minimum at nine or ten coordinates for nine five-symbol menus. Any hypothetical nine-cover has **at least seven balanced coordinates**, and **one balanced cut is crossed by at least five of their matchings**. These necessary conditions apply even if unbalanced coordinates are allowed. They do not settle nine versus ten.

There are 126 cuts. A balanced coordinate is the marked perfect matching corresponding to class sizes (2,2,2,2,1) and covers 16. Any other coordinate covers at most 12 (check the remaining positive partitions of 9 into five parts; a missing symbol covers zero). Write b for the number of balanced coordinates. For a cut C let r(C) count its balanced coverings only, and put
```
E = Σ_C max(0,r(C)−1),       J = Σ_C binom(r(C),2).
```
The balanced coordinates cover exactly 16b−E distinct cuts, so E≤4b−18 if all 126 are covered by the nine coordinates. Every pair of matchings shares an alternating balanced cut, hence J≥binom(b,2). And J≤bE/2, whence E≥b−1, forcing b≥6.

## Six balanced coordinates cannot suffice

If b=6, then E≤6 and J≥15. If every r≤5, J≤5E/2≤15. Equality would require E=6 and every repeated cut to have multiplicity five, contrary to each such cut spending four units of E.

Thus all six matchings cross one balanced cut. It consumes five units of E, leaving at most one for any other duplicated cut, which then has multiplicity two. At each vertex on one side of the common cut, six matchings use only five crossing edges, so some pair shares the edge at that vertex. Whenever two matchings cross the common cut and share an edge, their alternating union has at least two components and they also share another balanced cut. There is room for at most one such pair, because the sole other repeated cut has multiplicity two. The repeated edge at each of the five vertices must therefore belong to the same pair, making those matchings identical. Identical matchings share all sixteen cuts, contradiction.

## Why a cut is crossed at least five times

If every r≤4, then binom(b,2)≤J≤2E≤2(4b−18), which for b∈{7,8,9} leaves only b=8 or 9, both at equality. Every repeated cut must then have multiplicity four and every pair must occur in exactly one of these four-sets of matching labels. This would be a Steiner 2-design with block size four. For a fixed label its b−1 partners would be partitioned into triples, impossible for b=8 or 9. Therefore some cut has r≥5.

This uses the same balanced cuts as the [all-cut clock's forced Walsh cells](riemann-artin-balanced-clock-deletion-obstruction-walsh-cosets.md), but the obstruction here is a covering-by-matchings incidence budget, not an identity of the two problems. The fivefold cut provides a canonical first cut to fix when searching for a nine-coordinate cover.
