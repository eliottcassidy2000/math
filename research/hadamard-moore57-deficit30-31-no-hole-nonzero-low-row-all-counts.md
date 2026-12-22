# Diffuse deficit 30/31: no-hole completion if no low row is zero, for ALL k≤62

2026-12-22. Extends [the through-58-low theorem](https://github.com/eliottcassidy2000/math/blob/bce1f248109504c1146c2ad7a51e685f7173c15d/research/hadamard-moore57-deficit30-31-no-hole-smith-completion-through-58-lows.md) using the zero-shore pair budget, rather than treating the new ordinary spare count as independent errors.

**Theorem.** Let G have 3250 vertices, girth ≥5, maximum degree 57, T∈{60,62}, k≤T deficient lows. Suppose every low has a full neighbor and no full-full hole exists. Then unique Moore completion by T/2 edge additions. The extra no-zero-row condition is automatic for k≤58 (previous result). Only a zero low row or actual full-full holes can obstruct completion at these two deficit levels.

## Generalized support and Smith bound

Use the previous definitions δ_i, e_i=k−58+δ_i≤5 and low/full incidence B. For a nonzero modular left relation (or an odd-support vector in a mod4 lift), support S and complement Z with z=|Z|, every full neighbor of any supported low has another supported low. All low-pair direct/shared witnesses are distinct. Thus every supported row has no private column and deg(i)≤|S|−1+d_Z(i), so d_Z(i)≥z−e_i. By nonzero B rows |S|≥2. Their deficits imply T≥114−k, hence k≥52. No-square applied to two supported rows gives z≤11, so |S|≥41.

If k≤56, every supported row must be special δ≥2 (lack of private column gives δ≥58−k), but there are at most T−k≤10 such lows: contradiction. Suppose k≥57. The ordinary δ=1 rows have e=k−57∈{0,1,2,3,4,5}. At least 2k−T−z≥41 supported rows are ordinary. For each, d_Z(i)≥z−e. The square veto imposes
 (number ordinary supported rows) * binom(max(0,z−e),2) ≤ binom(z,2),
since a pair of zero lows has at most one common ordinary support neighbor. If z≥e+2, the ratio on the right to the binomial factor on the left is
 [z/(z−e)] [(z−1)/(z−e−1)] ≤ binom(e+2,2) ≤21,
contradicting ≥41 rows. Hence z≤e+1≤6 and |S|=k−z≥56.

This is stronger than the simple two-row bound. It preserves the entire pair budget over the zero shore. At least 56−(T−k)≥51 support rows are ordinary.

For an ordinary support row, the pair partner ledger has at most e≤5 spare units. The pairs that are neither a direct low edge nor an exact two-support full column are at most 2e≤10 per row. (Unused partners cost one; a column with m≥3 support entries charges m−2 excess and produces m−1 exceptional partners, bounded by twice its excess.) Over any odd field, group the nonzero coefficients into opposite-value pairs and choose a half of them containing no opposites (at least half the ordinary support, i.e. p≥26). Every pair in this chosen shore is an old low edge unless exceptional. Therefore induced min degree≥p−11≥15, and girth-five radius-two count 1+(p−11)^2>p (p≤62). Contradiction. This proves full odd-field rank directly, thus rational rank.

Binary kernel nonzero support ≥56; two distinct nonzero vectors would have XOR support≤12, impossible. Binary nullity≤1. A mod4 lift of its nonzero vector has odd support S. A two-odd-owner column containing an additional even low becomes exceptional; there are at most z≤6 more such partner exceptions per ordinary row, by no squares. Choose at least half ordinary odd support with identical residue mod4, p≥26. All nonexceptional pairs must be low edges; the min degree is now ≥p−17≥9. The radius-two count 1+(p−17)^2>p for p≥26 (or simply ≥82>62). Contradiction. Thus the Smith factors are all 1, possibly a single 2.

## Exact no-hole integral monotone repair

Use the previous theorem's algebraic expansion C=XB, X symmetric, X1=δ, M=X+LX+XL+X²−diagδ (where A blocks L,B,F and H blocks M,C,0). The only change in the half-integral exclusion is the size of the low block: any noninteger row has ≥56 fractional entries, hence symmetry forces ≥56 fractional rows. For Z=L+X, square-plus-diagonal energy ≥(56²−2·62)/4=753, whereas k√(k−1)+T≤62√61+62<547. Again impossible. Integral Z is 0/1 with zero diagonal by row sum minus diagonal Moore identity. The monotonicity proof is exactly the preceding theorem (e≤5, k≥52, δ_i≤11 at endpoints of a deleted edge, negative row support≤8, positive support≤19, combined old low degrees≥2(k−25)>k). Thus only additions occur.

## Remaining obstruction

A low with zero B row has no full neighbors. There cannot be two such lows i,j: their degrees within D sum to ≥114−[T−(k−2)]≥k+50, violating the pair common-neighbor cap k+1. Hence at most one such coordinate needs separate treatment. For it, the exact formula C_i=1−Σ_{j∈N_D(i)} B_j holds, but 1 need not be in the row span of B; this is exactly the residual gluing problem, not an unspecified rank issue.

Three fresh archive mechanisms:
- [September binary support/7×13 incidence](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/04-computation/lrc_private_support_7x13_incidence_h1_probe_20260815.py) motivates counting pairs of zero coordinates, not only their total.
- [Davenport disjoint-support defects](https://github.com/eliottcassidy2000/math/commit/ce637a6ab3b78e3e06cac0ccd109a05db7418933) motivates choosing a common non-opposite residue shore instead of a Ramsey thinning.
- [Fixed-spine mod-four obstruction](https://github.com/eliottcassidy2000/math/commit/87d732d03afc5b52367cf287aabf6ee0e233426e) separates mod2 kernel from its actual integer lift.

Peer connections: Littlewood's dyadic nonlift, Heraclitus's exact Moore repair, Riemann's relative private-column concentration. The pair budget now handles all ordinary spare counts through five, but does not yet remove the zero-row or full-hole cases.