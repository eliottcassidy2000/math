# Distinct nonzero-sum cubic weights all give S6

Let p>5, and let the three cubic weights in F_p be distinct with nonzero sum. On each generic slice with prescribed first two unweighted moments, the degree-six geometric and arithmetic monodromy is S6. Thus the finite-cube coverage tends uniformly to 91/144 and the mean squared ordered count tends to 2, with O(p^−1/2) errors. This refines [the explicit (1,2,4) certificate](https://github.com/eliottcassidy2000/math/blob/0c363d9cb76fe803b15720cf890726c006c04258). Together with [the two-equal-weight classification](https://github.com/eliottcassidy2000/math/blob/8412efcf762385f701ab57c539295b5f1f2b61cd) and [Shannon’s distinct zero-sum classification](https://github.com/eliottcassidy2000/math/blob/c009cd73d3b02bafafabc5166305813a5eef7419/05-knowledge/results/shannon_erdos1192_zero_sum_cubic_full_sheet_classification_20261212.md), it separates the possible weighted-cubic regimes. Not an integer basis claim.

Over the algebraic closure use centered Fourier coordinates c,u,v with uv=d. After dividing by the weight sum, put α,β for the two nonconstant Fourier coefficients, indexed so that along v=0 the restriction after subtracting its constant is u³+3cαu²+3c²βu; along u=0 interchange α,β. Distinctness of the original weights is equivalent to α³≠β³: if the cubes agree and are nonzero, cyclically rotate the three weights to make the coefficients equal, forcing the two conjugate positions to have equal weights. If both vanish the original weights are all equal.

## Primitivity on a generic conic

The Laurent map on u with v=d/u has poles of order 3 at 0 and infinity. A decomposition of degree six would have inner degree 2 or 3, by Lüroth. For inner degree 2 the outer map of degree 3 must have just one triple pole: if it had two poles, each would have only one preimage, giving even orders, not 3. The two simple poles of the inner chart over that triple pole are swapped by its involution u→k/u. Matching Laurent cubic coefficients forces k³=d³. Matching the quadratic coefficients 3cα and 3cβd² forces α³=β³ (also when one coefficient is zero). Contradiction to distinct weights.

For inner degree 3 the outer map of degree 2 cannot have a double pole because the pole orders of the composite would be even. It must have two simple poles, each pulled back to a totally ramified point of the inner cover. Those points are 0 and infinity; the inner map is equivalent by a fractional linear target change to u³. Then the Laurent function can only have degrees divisible by three, contrary to its generic nonzero quadratic term. Thus no decomposition exists and the geometric action is primitive.

## At least one isolated simple branch value

To find a transposition, specialize c=1 and let d→0. The two line restrictions, shifted by their common central value, are
```
u³+3αu²+3βu    and    v³+3βv²+3αv.
```
A simple nonzero critical point of either line persists on the smoothed conic by the implicit function theorem (or Hensel). Any other finite critical value tending away from the central value must tend to a critical value of one of the line restrictions: if one variable tends to a finite nonzero value, use it as coordinate and set the other to d divided by it; if both tend to zero the value is central. A non-pole critical point cannot tend to infinity in either coordinate, since the nonzero cubic leading term then dominates the derivative. These statements can equivalently be checked over the field of formal Puiseux parameters for d.

If both line cubics have simple critical points, their two critical-value pairs have different midpoints, the difference being 2(α³−β³). So at least one noncentral critical value is unique between the two lines: if the pairs differ, each has a unique element and at most one of those could be the central value. That unique simple value survives the smoothing.

If one line degenerates, say β=α², then α≠0 and α³≠1, by distinctness; its only critical value is −α³, and the other line has two distinct critical values. For neither of them to be a usable isolated simple value, the latter pair would have to be exactly {0,−α³}. Its midpoint is 2α^6−3α³, forcing α³=5/4. But its squared gap is 16(α^4−α)^3=5/16 at that value, not the required α^6=25/16, in characteristic p>5. Thus one usable branch remains in this case too. Generically over the smooth slices the branch point is simple and isolated, giving a transposition. A primitive group containing a transposition is S6 (the conjugate-transposition graph defines blocks).

## Uniform count

All covers have bounded degree. Failure of a usable simple isolated branch is an algebraic exceptional locus of bounded degree (for instance, use the multiplicity strata of the discriminant/resultant polynomials in the branch value). The argument on c=1 proves generic success; hence there are O(p) exceptional slices, uniformly in these weights. On every nonsingular conic the two poles of order three prevent a constant component; on each line of a singular conic the cubic leading term is still the nonzero normalized weight sum. Therefore exceptional slices have bounded fiber multiplicities. Apply the same Chebotarev fixed-point count and ordered-pair orbit count as in the (1,2,4) proof. Arithmetic monodromy cannot exceed S6 and contains the full geometric group.
