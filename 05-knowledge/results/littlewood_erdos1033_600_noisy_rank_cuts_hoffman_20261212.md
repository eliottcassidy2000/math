# Simultaneously noisy degree cuts and clique counts

December 12, 2026. The [arbitrary-cut stability theorem](https://github.com/eliottcassidy2000/math/commit/e77932d64b4f4f3b2a5bc9d0e0cb42917d56b535) assumes the clique-degree cuts are exact. They can be noisy, even near ties: the same exponent holds for joint error, for every fixed cut pattern. The additional input is [Hoffman's error bound for consistent linear inequalities](https://nvlpubs.nist.gov/nistpubs/jres/049/4/V49.N04.A05.pdf).

Normalize both part lists to total 1, and retain q=k−s≥2 moments and s proper rank-cut sums. Let η be the largest absolute difference in marked cut sums and ε the largest difference among power sums of degrees 2 through q. For fixed k there is C_k independent of the cuts and lists such that

```
sum |a_i−b_i| ≤ C_k (ε+η)^(1/q).
```

The same conclusion holds with retained clique counts in place of power sums. The exponent is sharp even for each individual cut pattern, not just in the worst pattern, by the local-coordinate and affine scaling argument in [the matching-error note](https://github.com/eliottcassidy2000/math/blob/5be9422415a4e81f3877ea66f7bf6908a728f9d3/05-knowledge/results/littlewood_erdos1033_600_multicut_sharp_holder_stability_20261212.md).

## Repair the cuts before using moments

For sorted a, form the polytope P_a of x such that x is nonnegative, nondecreasing, has total 1 and has the marked cut sums of a. This is nonempty (it contains a). Its inequality matrix consists of the sortedness and positivity rows and two opposite rows for each equality. The matrix depends only on the positions of the cuts, never on the sizes. The largest violation by b is at most η since it is itself sorted and normalized. Hoffman gives a b′ in P_a with

```
||b−b′||_1 ≤ H η
```

for a constant H depending only on that fixed matrix. Equivalently one can find the repair by minimizing sum_i u_i under x in P_a and −u_i≤x_i−b_i≤u_i. All entries of b′ lie in [0,1]. Because |u^j−v^j|≤j|u−v| there, the largest retained moment error between a and b′ is at most ε+qHη. Apply the exact-cut stability estimate and the triangle inequality. Since η≤1 and there are only finitely many patterns for a fixed k, the displayed bound follows. Newton's identities give the translation from clique-count errors on the compact unit-mass simplex.

For q=1, the cuts identify every adjacent difference of prefix sums directly; the matching error is at most 2kη. No separation between consecutive sizes or between marked blocks is required in either case.

## Ordering matters during repair

Naively shifting every entry in each block by the discrepancy of that block's average need not preserve order. For example, take a=(0,1,1,2)/4 and b=(1,1,1,1)/4 with a cut after the second entry. In that direction uniform shifting happens to preserve order; in the reverse direction the blocks of a become (1/8,3/8) and (1/8,3/8), crossing at the cut. The polytope repair enforces order even when a numerical separator does not exist for the naive shifts. This result is confined to the complete multipartite dictionary and does not settle the fixed-cap Erdős limits.
