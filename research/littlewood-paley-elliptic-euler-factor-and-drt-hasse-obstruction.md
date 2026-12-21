# Point counts from a Paley tournament, and where the analogy breaks

Fix an odd prime power q≡3 mod 4. In the Paley tournament write a→x when χ(x−a)=1, with χ the quadratic character. Mark three distinct vertices a,b,c. Let O count their common out-neighbors and I count their common in-neighbors. Then for the nonsingular elliptic curve E: y²=(x−a)(x−b)(x−c),
```
a_q(E)=q+1−#E(F_q) = 4(I−O).
```
The elliptic curve therefore reads a **signed one-vertex extension imbalance**, not the isomorphism type of the bare marked triangle. In Paley(19), marks (0,1,2) and (0,1,8) give the same labeled directed cycle. Their (O,I) are (2,2) and (3,1); their traces are 0 and −8, and their point counts including infinity are 20 and 28.

## From the archived attachment table to an intrinsic statistic

The [previous quartet calculation](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/euler_paley_quartet_trace_mod8_joint_deck_20261212.md) records a full sign histogram after a projective chart choice. The [one-attachment alias calculation](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/hardy_paley_one_attachment_alias_multiplicity_20261211.md) explains why even the full trace read does not determine j. Here the intrinsic formula isolates the part that survives in *any* doubly regular tournament, and gives an extremal counterexample to extending the elliptic bound to that larger class. Compare [Brouwer and Martin's Paley graph triple-intersection calculation](https://doi.org/10.1016/j.ffa.2022.102010) in the undirected case.

Let S be the skew sign matrix of a regular tournament: S_ax=+1 for a→x, −1 for x→a, zero on the diagonal. For x outside the marks let u,v,w be its three signs. Four times the difference of the all-plus and all-minus indicators is u+v+w+uvw. Across outside vertices the single-sign sum is zero, because each row sum is zero and the deleted internal block is skew. Therefore
```
T_abc = Σ_x S_ax S_bx S_cx = 4(O−I).
```
In Paley, T is the cubic character sum. Each finite x contributes 1+χ((x−a)(x−b)(x−c)) points and there is one point at infinity, proving the trace identity. At a good prime p≡3 mod 4 with all three roots defined and distinct mod p, this gives the local Euler polynomial of the split cubic over ℚ: 1 + 4(O−I)U + pU². For a nonzero leading scalar, multiply the trace by its quadratic character.

## What two-vertex regularity does and does not control

Every doubly regular tournament on q vertices has column Gram matrix qI−J, hence an exact universal second moment:
```
Σ_{a<b<c} T_abc² = q(q−1)(q−3)(q+1)/6.
```
Expand the square and fix its two column indices x,y. If x=y, the products S_ax S_ay are q−1 ones and one zero, giving the elementary symmetric sum e₃=binom(q−1,3). If x≠y, there are q−2 signs and two zeros, their sum is −1, and their sum of cubes is again −1. Newton's identity gives e₃=(q−3)/2. Summing those two cases proves the formula. Thus the mean-squared triple statistic is fixed by the same pairwise Gram matrix in every doubly regular tournament, even when there is no elliptic geometry.

Nevertheless the Hasse bound |T|≤2√q is **not** determined by double regularity, even at prime order. There is a doubly regular tournament on 31 vertices having T=−28 on one marked triple, compared with the elliptic bound 2√31. This is extremal for the cubic sign product: at each of the 28 outside vertices an odd number of the three marked arcs points into the marked set. It does not mean that all 28 vertices beat all three marks. The cyclic triple has exactly seven common in-neighbors and no common out-neighbor. An explicit construction starts with the normalized skew Hadamard H of order 8 from Paley(7): H_00=1, first row all +1, first column below the diagonal all −1, and remaining block I+S. Rows labeled by field vertices 0,1,3 (matrix indices 1,2,4) have entrywise product −1 at *every* column, including the diagonal marks. This is checked by the quadratic residues {1,2,4} in F₇. Double by
```
H ↦ [[H,H], [−Hᵀ,Hᵀ]].
```
Block multiplication preserves the skew Hadamard equations and the normalized first row. The three marked rows stay in the upper half and repeat their product in both halves. After twice doubling, delete the first row and column and subtract the identity. Its skew core has Gram matrix 31I−J, so it is doubly regular; the 28 unmarked entries of the row product are still −1. The same construction produces T=−(q−3) at every size q=2^k−1, k≥3.

This identifies the information lost by replacing a Paley realization with a matrix having the same pairwise Gram identity: exact global variance survives, while the pointwise elliptic bound can fail maximally.

## Scope relative to the linked rank manuscript

The [December 19 rank preprint and source](https://github.com/openai/math/tree/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026) concerns rational Mordell–Weil rank and analytic vanishing at s=1; its README describes separate arguments for the two inequalities and distinguishes the leading coefficient. The tournament formula gives a local good-prime Euler factor in a split chart, not the rational rank, an analytic continuation, the order of vanishing, or a verification of the manuscript.
