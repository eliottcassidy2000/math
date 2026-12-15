# Exact Ferrers fault distance in simultaneous residue-separated clumps

Extend the [multiaffine formula](https://github.com/eliottcassidy2000/math/blob/5e0c77c88288e6e5ac1979f668bc3ac76dd07e3c/research/project11-multiaffine-ferrers-weighted-site-distance.md) and [higher-degree divided-difference bound](https://github.com/eliottcassidy2000/math/blob/3917fc6c0ef35a96e81a1037053cbc549365cb87/research/project11-higher-degree-ferrers-value-fault-bounds.md). When every axis has a single separation scale, no constancy of any coefficient along any axis is needed. The answer is exact for any finite downward-closed monomial bank and positive product site weights.

Let R be a DVR with π, S_i finite sets of nodes in R with n_i=|S_i|, and suppose every two distinct nodes on axis i have distance valuation a_i (choose any nonnegative a_i for a singleton axis). Let A be a nonempty finite downset of exponents in ∏_i[0,n_i−1]. Give the bank the common positive precision H. A coefficient vector is primitive if at least one coefficient is a unit. Let W_i(k) be the sum of the n_i−k smallest positive weights on axis i. The minimum visible site weight of a primitive polynomial from A is
```
0                                  if H ≤ max_(α∈A) ⟨a,α⟩;
min_(α∈A) ∏_i W_i(α_i)            otherwise.
```
The first branch is a sharp precision threshold for all nonzero primitive inputs, not an estimate for a freely chosen rational lift.

## Keep one common marked polynomial

Translate each axis by one actual node c_i. Translation is a triangular automorphism over R of the finite coefficient bank because A is a downset; it preserves primitivity. In the translated coordinates substitute X_i=π^{a_i} Z_i. This is a *single* change of frame on the whole box. The Z_i nodes are distinct modulo π by assumption. If H>max⟨a,α⟩, the minimum valuation v of the scaled coefficients is <H, because some original translated coefficient is a unit. Divide by π^v once, and reduce to a nonzero polynomial f over the residue field on the entire grid. Each nonzero value of f certifies a visible value of the original polynomial.

For clarity, the weighted field footprint in this box needs only the lexicographically largest exponent β of f. The leading first-axis coefficient is a polynomial on the other axes with leading exponent (β₂,…); by induction the remaining tuples where it is nonzero have total weight at least ∏_(i≥2)W_i(β_i). On each such tuple at most β₁ first-axis values are roots, so the surviving first-axis weight is at least W₁(β₁). This proves the displayed lower bound without assuming the y-tail coefficients are constant.

For sharpness at α choose roots at the α_i heaviest nodes on each axis and take the product of their linear factors. Its leading coefficient is one, its support is in the downset, and every nonroot value has valuation exactly ⟨a,α⟩. This proves both branches and shows why the physical weights need to be multiplied, not averaged. The same proof gives a sharper bound for any given primitive polynomial from the leading exponent of its reduction in this marked frame.

## What this says about the usual corner formula

In this separation regime the one-axis degree <d distance at precision h is zero for h≤a(d−1) and W(d−1) otherwise. Consequently the two-axis corner minimum from the affine theory agrees with this formula in *every* degree, even with arbitrary higher coefficient variation. The earlier constant-tail theorem instead tolerates an arbitrary base grid, which this result does not. These two exact regimes are complementary. Row-dependent precision or a base axis with more than one separation scale does not permit one global normalization plus one residue-field footprint; those are separate tests. This is a raw integral value statement, not a construction of the global arithmetic source.

The [canonical residue-tree card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) supplies the distinction: a single scale gives one normalized distinct bank; multiple scales must retain divisibility data in the individual branches. The [scalar p-ordering observer](https://github.com/eliottcassidy2000/math/blob/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d/research/project_zeros_scalar_interpolation_p_ordering_observer_precision_20261215.md) shows where such extra steps are already exact in one axis.
