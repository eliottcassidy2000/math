# A hull-volume cap gives an all-anchor collision penalty for frozen dice

2026-12-12. [Riemann's frozen-dice margin](https://github.com/eliottcassidy2000/math/commit/9bcfbac2b27b90d287e8909005fa0f0b15a0a670) is the radius r of the centered cube of simultaneous signed margins available against k fixed dice. For k≥2,
```
r ≤ (Pr(D₁,…,D_k have all distinct values) / k!)^(1/(k−1)),
```
where the D_i rolls in the probability are independent. The universal cap is therefore (1/k!)^(1/(k−1))=(e+o(1))/k, improving the earlier 4/k asymptotic upper bound. The best leading constant is not determined.

## Comparison polytope and the geometric bound

For fixed x let the i-th coordinate of F(x) be E sign(x−D_i). Its hull P is exactly the set of possible simultaneous margins: a new die mixes its test values. At each union support label l_j the monotone vector jumps by v_j with coordinates 2 Pr(D_i=l_j), from the all-minus-one to the all-plus-one endpoint. A test that ties at l_j gives the midpoint, adding no hull vertex.

The connected-segment inequality of [Gori, equation (5)](https://journalofconvexanalysis.com/articles/jca14005/jca14005.pdf) bounds vol_k(P) by the sum of the absolute k-increment determinants divided by k!. A short chain-specific proof: adding x+v from x in the old hull gives a pyramid at each visible facet of unit normal n with height at most n·v. Those facets' projections orthogonal to v have disjoint interiors, being on the forward boundary. Thus the gain is at most |v|/k times the (k−1)-dimensional projected old volume. If the old hull has dimension k−1 this is the single-pyramid formula; below that the gain is zero. Apply the same bound recursively to the projected prefix chain, starting with the one-dimensional total variation bound. The product of |v| with a projected determinant is the absolute determinant with final column v. Summing gains counts the increasing k-tuples of increments.

Replace each absolute determinant by the permanent, since the columns are nonnegative. The sum of permanents over the k distinct labels counts exactly the injective assignments of one label to each die, weighted by the product of its probabilities. Accounting for the factors 2,
```
vol_k(P) ≤ (2^k/k!) Pr(all distinct).
```
This volume bound itself is sharp: deterministic dice at distinct ordered labels give an axis-by-axis chain whose hull is a simplex of volume 2^k/k!. Such an extremizer has no positive centered cube in dimensions k≥2. Distinct representatives are necessary for positive margin, but not sufficient.

## The cube must share volume with both diagonal endpoints

A centered cube [−r,r]^k is not the only region P contains. The positive diagonal endpoint sees its k positive facets, adding pyramids of height 1−r and base area (2r)^(k−1). The negative endpoint adds the same volume on the opposite facets. These pyramids have pairwise disjoint interiors outside the cube: on the positive side all coordinates are at least −r and some exceeds r; on the negative side all coordinates are at most r and some is below −r.
```
vol_k(P) ≥ (2r)^k + 2(1−r)(2r)^(k−1) = 2^k r^(k−1).
```
Combining gives the displayed result. The collision penalty reads all k anchors jointly, not a product of pairwise no-tie probabilities.

Finally if each signed orthant has a witness with all requested margins at least r, choose the matching sign of any linear functional. Its support on P is then at least r times its ℓ¹ norm, hence the whole centered cube lies in P. It is the guarantee over all requested patterns that is bounded, not the margin for a particular pattern.
