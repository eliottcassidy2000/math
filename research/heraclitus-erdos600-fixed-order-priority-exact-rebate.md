# Erdős 600: an exact fixed-size priority rebate without overflow

Continue the [independent-priority quota bank](https://github.com/eliottcassidy2000/math/blob/dad16071ae43defb625a18e20de2ff76819c2510/research/heraclitus-erdos600-priority-quota-rebates.md). One can keep the original *exact* k-site order budget throughout, without paying its overflow penalty or assuming positive correlation under sampling without replacement. This gives an exact local evaluation algorithm and an existence bound for the quota-repaired graph, not a proof of the same-order gap.

Take a uniformly random k-set and uniformly order it. Keep each site if it is among the first rₑ selected pages of every relevant book Wₑ containing it. All quotas hold, so after cloning the retained sites, pad with isolates to order n+k. Every old edge stays and every edge has a surviving page if the input did. For exact gain we need one- and two-site survival probabilities.

## Multivariate coefficients

For one marked site v, condition that it was included. Each other site x gets polynomial choices 1 (not selected), Z (selected after v), or Y∏zₑ (selected before v), with the product over its incidence to books containing v. The variables zₑ count earlier selected pages. Multiply the n−1 factors. For A+B=k−1, retain coefficients of Y^A Z^B with each zₑ exponent at most rₑ−1, and multiply by A!B!. Sum and divide by (n−1)_(k−1). Finally multiply by k/n to remove the conditioning. The count is exact because among ordered k-sets containing v each assignment to the two lanes has A!B! internal orderings, and all k positions of v contribute the same denominator (n−1)_(k−1) per position.

For two marked sites u,v, condition on inclusion and relative order u before v. Multiply the n−2 polynomials
```
1 + Z + Y · product_(e requiring a middle contribution of x) z_e
      + X · product_(e requiring an early contribution of x) z_e .
```
An early site (before u) contributes on every binding book through either mark containing x. A middle site contributes only to books through v containing x. A late site contributes to neither. The quota threshold on a shared book is rₑ−2 rather than rₑ−1, because u already uses one place before v and the later test is stronger. Retain X^A Y^B Z^C with A+B+C=k−2 meeting all thresholds. Multiply by A!B!C!, sum, and divide by binom(k,2)(n−2)_(k−2). Average with the opposite relative order and multiply by k(k−1)/(n(n−1)). The denominator counts all ordered lists of nonmarks with the two chosen locations in their prescribed order. If k<2 the joint probability is zero.

Only the union of page sets through the marks needs book variables; for all other vertices the factors are identically 1+X+Y+Z (or 1+Y+Z). Truncate each book exponent as it grows; no rejected monomial can reenter. Thus for bounded page-neighborhood size the rest of the computation is just a multinomial coefficient convolution in the lane sizes. This also gives an independent exact check on the old priority-product bound when both apply.

## Exact gain and a diagnostic

If P_v and P_uv are these output probabilities, some repaired graph has at least m+ceil(Σ_v deg(v)P_v+Σ_(uv∈E)P_uv) edges. This uses exact joint retention, not a product assumption. For a disjoint union of K₅s at new cap 5, the procedure keeps exactly the earliest min(j,2) sites in each component with j selected. In a specified component the number J of selected originals is Hypergeom(n,5,k). The expected edge gain per component is exactly E[4 min(J,2)+1_(J≥2)] (the edge rebate is retained exactly). At k=n it gives nine per component, matching the deterministic quota certificate. Unlike the independent-priority method there is no artificial loss at k close to n.

The fixed-size page rule differs from [independent deletion receipts](https://github.com/eliottcassidy2000/math/blob/99bc00fffd7faff6c1394bb044c08f4984b807f2/research/euclid-erdos600-book-quota-uniform-marginal-alteration.md): the coefficient scheme evaluates the selected-set distribution exactly, rather than optimizing a union bound on marginals. The resulting graph still has order n+k.
