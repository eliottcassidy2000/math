# Exact page spread on every square two-sided omission host

The [unit-spread law and universal bound three](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md) leave only width two to classify. Here are two scalar tests deciding it on every square host, extending [Heraclitus's first mixed rung](https://github.com/eliottcassidy2000/math/blob/f7780425b3be7cd0c850579fa59643e78e777dad/research/heraclitus-erdos-rectangular-omission-spread-one-and-first-rung.md).

First suppose 0≤a<s². For arbitrary a, the final four-block test below applies directly without any periodicity assumption. A uniform tally shifts page counts uniformly, but subtracting that tally from an arbitrary board could create negative omission entries.

Take a=qs+r, 1≤r<s and 0≤q<s, with l=s−r. Then minimum spread is at most two exactly when one of these holds:
```
(A) q≤r and lq≤r(q+1).
(B) q+1≥r and l·max(0,q−l)≤r(q+1−r).
```
Combine this with the unit law to identify the exact optimum; r=0 is already covered by that law. When q=1 these inequalities reduce to l≤2r or r≤2.

## Proof

Use [Heraclitus's balanced-margin reduction](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md). Set X=a−2q. The page baseline is X, X−1, or X−2 according to whether the cell is low–low, mixed, or high–high. A width-two interval cannot start below X−2 by nonnegativity on low–low. Nor can it start at or above X: the low page row has average X+q/s and the high one has average X+(q−s+1)/s. If q<s−1 the latter is below X. If q=s−1 the high row would be all X; then the high–high omissions need two per cell and the mixed cells one, costing l+2r=s+r>q+1 in each high row. Thus only the intervals [X−2,X] and [X−1,X+1] remain.

In [X−2,X], low–low omissions are zero, mixed entries have cap one, and high–high cap two. This forces q≤r and lq≤r(q+1). Conversely put aggregate mass lq in each mixed rectangle and the remaining r(q+1)−lq in the high–high square. These block masses give a feasible fractional table when distributed uniformly in each block: the mixed capacity follows from q≤r and the high–high cap from q+1≤2r. Integral flow rounding inside the original cell bounds gives the desired integer board.

In [X−1,X+1], subtract one from every high–high omission. The residual high quota is Q=q+1−r, which must be nonnegative. The residual caps are one on low–low and two elsewhere. Thus each directed mixed rectangle must carry mass at least l(q−l)_+ to absorb any excess low quota, giving the stated necessity. For sufficiency choose the same mixed mass
```
T=max( l(q−l)_+, r(Q−2r)_+ ).
```
It is at most rQ, lq and 2lr. For the second term, r(Q−2r)_+≤lq because it vanishes when r>l (as Q≤l), and otherwise rQ≤lq. Its mixed capacity bound follows from Q≤l. The bounds for the first term follow from the hypothesis and q≤l+r−1. Fill each mixed block uniformly with mass T and the two square blocks with the remaining quota uniformly. Flow integrality again suffices.

## Four-block test for arbitrary sizes and apex counts

This is also a compact replacement for a list of prefix cuts when both margins are balanced. For each shore split its rows or columns into the low- and high-quota sets. Denote their total quotas by U_L,U_H and V_L,V_H. Each of the four rectangles has constant cell bounds N≥L_ij, N≤R_ij, from the proposed page floor and cap; multiply by its area to obtain block bounds L' and R'. First reject a nonempty block with inverted cell bounds. If the low–low total is z, the four totals are
```
z, U_L−z, V_L−z, a−U_L−V_L+z.
```
Intersect the four intervals that require these totals to lie within their block bounds. Nonempty intersection is necessary and sufficient: averaging within each nonempty block gives a feasible fractional table with the exact individual quotas; the original integral transportation problem then has an integral solution. An empty block simply forces total zero. This avoids rounding the average as if each cell in a block had to stay equal.

## Transfer ledger

- [Hadamard's product table](https://github.com/eliottcassidy2000/math/blob/522d391f9f3551ada26bcc2319d1eb62edc6220c/research/hadamard-erdos-rectangular-omission-universal-spread-three.md) similarly separates a fractional construction from the integer rounding step.
- The atlas [product Ferrers profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md) motivates partitioning by row and column types before intersecting the constraints.
- [March's tournament backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d), [July's T-join parity obstruction](https://github.com/eliottcassidy2000/math/commit/f08e6725375cedd4ddfc7180bcd102c8a3d242ae), and [October's paired-cell guard degree](https://github.com/eliottcassidy2000/math/commit/31c118ba7e12c021de9912e80764c3641164828f) are revisited with the resulting distinction: named degrees decide forced mass, but the return step to integer feasibility here is flow, not parity or a tournament relation.

This concerns only the shared omission model, not either unrestricted Erdős problem.
