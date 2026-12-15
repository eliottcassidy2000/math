# Exact three-rail Gilbreath screen before the quadratic Pascal threshold

This extends [Erdős's two-edge correction](https://github.com/eliottcassidy2000/math/blob/0a638af6e21fd38736305fab64693d2f5628a588/research/gilbreath_near_dyadic_two_edge_wide_band_exact_repair_20261215.md) and [Littlewood's corrected linear band](https://github.com/eliottcassidy2000/math/blob/5341e2921982db92bbbb30b97140c6e5ed8cdc35/research/gilbreath_right_edge_excess_linear_band_two_spectra_20261215.md). In the **nonnegative pinned-wall model**, for every odd k≥11, even E≥2, and r=k+E<binom(k,2), the eight candidate colors have a complete finite test. The new rail is the one ending at the penultimate leaf of B: it is interior to B and exterior to A. A bottom-row witness needs it already at k=11, E=20. This is not a consecutive-prime realization or a wall proof.

## Exact state test

The two parents A,B are in column K=k+1, with B=2^(k+1)−2r and A≥B. As in the [Pascal defect identity](https://github.com/eliottcassidy2000/math/blob/b2c6bc1cbafab8067625f03e6c3e7ab985c5db0f/research/gilbreath_pascal_first_column_defect_sharp_five_colors_20261215.md), a minus at a node is **left minus right**, allowed only if nonnegative, and charges its subtracted right height to the half-defect with the relevant Pascal multiplicity. First-column zeros can only occur at the four outside positions 0,1,k,k+1. Let their flags be a,b,c,d. The initial half-defects are a+kb+c and b+kc+d, and the latter has the parity of r. Thus the four possible triples (b,c,d) are (0,0,1),(1,0,0),(0,1,0),(1,1,1), with a free.

The c=0 colors are all attainable. Take a right-edge path up to column k, whose unaltered inward neighbor is maximal, with half-defect r−b of parity d; the elementary reflection reaches all admissible parity values up to 2^(k−1). The leftmost B zero b is outside that path, and only enters with coefficient 1 at the final plus. A stays all-plus, satisfying its budget.

For c=1, take H to be the first integer h≥3 with 2^(h−1)>2h+3E, and set J=H−1. The two right-hand half-defects at column 1 are (v,w)=(1,d), on the penultimate-ending and last-ending rails. At column j=2,…,J, writing U=2^(j−1), take independently
```
v' = v  or  U−v,
w' = w+v  or  U+v−w  (second choice only if v≤w).
```
The entries on the right sides are all from the **previous** column. Also choose a left charge (L_B,L_A)=(0,0); if b=0, one may instead choose a single j=2,…,J and set (L_B,L_A)=(2^(j−1),2^(j−1)(K−j)). The color occurs **if and only if** some resulting states satisfy
```
a+kb+v+L_A ≤ r,          b+w+(K−J)v+L_B = r.
```
No determinant, actual prime heights, or positivity beyond the pinned nonnegative model is hidden in this test.

## Why the test is complete

The extra B half-defect beyond the leaf charge is at most E. For any ancestor input in column j−1, the initial zero flags in its interval have total half-defect ≤j (only the first, penultimate and last B leaves can be zero). Its inherited minus charges cost ≤E, since each reaches B with positive multiplicity. Thus its height is ≥2^(j−1)−2j−2E. At j≥H this exceeds E, excluding every positive minus there. Also H≤k−2: already 2^(k−3)>(3/2)k(k−1) for k≥11, and 2(k−2)+3E is below the latter bound. So j≤J implies n=K−j≥4.

Now consider the first positive minus in B that is on neither exterior edge nor the penultimate-ending rail. Its start within B is i∈[1,n−2]: i=0 is the left edge, i=n is the right edge, and i=n−1 is the penultimate-ending rail. Its leaf interval excludes all three possible B zeros and cannot contain the support of any earlier charge on those three rails. Therefore both parents are maximal. Its charge is 2^(j−1). If i=1 its multiplicity in A is binom(n,2) (the same start is offset i+1 in A); if i≥2 its multiplicity in B is at least binom(n,2). In either case the weighted cost is at least 2 binom(k−1,2)>binom(k,2)>r. For the first inequality compare consecutive j: the ratio is 2(n−2)/n≥1 over the required range. This excludes the first such minus, and therefore all of them. Zero-cost minus gates may be replaced with plus without changing a height.

The three remaining rails do not mix at j≤J except for the incoming penultimate-to-right neighbor. The penultimate rail has a maximal left parent, hence v'=v or U−v. The right rail sees both previous defects and is permitted to subtract the right height iff its left height is at least as large, i.e. v≤w. The left rail can use a positive minus only while its left input is maximal, since its right input is maximal; when b=0 the first such choice creates a defect, and a second one is illegal. Its charge to A is multiplied by K−j. Ancestors of A outside B may add nonnegative charges to A only; these never help, so take every such gate plus. All later gates may be taken plus. The charges on the penultimate rail contribute v−1 to A; at B their multiplicities increase by K−J beyond those already folded into w. The result is precisely the two displayed terminal bounds; equivalently among the boundary flags B has already included all but the leftmost leaf in w+(K−J)v. Conversely, choose any accepted branches and fill every other gate with plus. This realizes the two parents at the claimed heights; the terminal next corner can choose A−B or A+B with equal mod-M residue. This proves both directions.

The state table can keep one witness per (v,w). At column j the eventual B half-defect is at least b+w+(K−j)v, so states beyond r can be dropped. Both state coordinates are ≤r and the depth is O(log(E+2)); this gives a polynomial-in-k-in-this-band exact dynamic test. This is a finite-state arithmetic description, not a distributional model of prime gaps.

## Witnesses and replay

At k=11,E=20, (a,b,c,d)=(0,1,1,1), take a minus in each of the two right-hand rails at column 3; column 2 permits a redundant zero-charge minus on both. This reaches (A,B)=(4068,4034); their half-defects are (14,31). With b=1 the left rail cannot help, and the right-only spectrum rejects the needed value. A different witness at k=19,E=58 needs a column-3 left move; the parents are (1048438,1048422). [Replay](../04-computation/gilbreath_three_rail_prequadratic_replay.js) checks 4,440 color panels, produces 4,074 exact full-cone witnesses, and finds 761 admitted panels that fail when the penultimate rail is disabled. Extending the cutoff by one leaves every tested verdict unchanged. The coordinate proof, not this sample, establishes exclusion.

- [March Cayley–Delannoy draft](https://github.com/eliottcassidy2000/math/blob/f87e90820a423c737921d0c9b6790ee3e741759e/03-artifacts/drafts/cayley-delannoy-tournaments.tex) counts marked diagonal path steps with direction-dependent weights. Here the Pascal multiplicities distinguish the two neighboring owners of a charge; replacing them by a single count loses the interior witness.
- [July equioscillating covering ladder](https://github.com/eliottcassidy2000/math/commit/edf704f2a2241f045264b06090cde4d00a2ba139) separates a continuously ordered budget from a discrete membership constraint. Likewise a sufficient Pascal budget is not the exact acceptance test; the pair of reachable rail states is.
- [October Berggren contact-growth audit](https://github.com/eliottcassidy2000/math/blob/8f5a8601850ae27127fe6282358f6fce8c99d330/05-knowledge/results/square_sum_contact_cusp_lower_bound_20261019.md) distinguishes the marked chart from an unlabelled rational parameter count. Here the penultimate rail is simultaneously an interior route and an exterior route in two different frames.
