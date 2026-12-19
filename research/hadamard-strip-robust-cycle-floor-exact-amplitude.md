# Exact robust floor amplitude on a one-square-wide strip

The [dual-flow bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d425948e2db962b5ed1053e27c3a31791e14f631/research/euler-planar-matching-floor-dual-flow-exact-budget.md) optimizes prescribed face circulations. On a strip of n unit squares it is also optimal among **all possible signed circulations**, without requiring any face sign in advance.

Let B be the largest independent integer perturbation per edge, and require the alternating circulation on every simple cycle to remain nonzero under all such perturbations. The least possible maximum absolute edge weight is
```
A_min = ceil( (4B+1)n / (2n+2) ).
```
For the upper bound prescribe positive circulation 4B+1 on every unit square. A simple cycle bounds a consecutive run of ℓ squares, whose perimeter is 2ℓ+2. The run has circulation (4B+1)ℓ>B(2ℓ+2). The dual-flow cut bound is attained by the full strip: any subset of s faces breaks into t runs with boundary size 2s+2t, so its supply/boundary ratio is at most (4B+1)n/(2n+2). Integral flow gives the stated amplitude.

For the lower bound any robust assignment must make each cycle magnitude > B times its length, since sums of independent integer perturbations fill every integer in the allowed interval. If A<A_min, then for B>=1 we have A<=2B. Adjacent squares cannot have opposite circulation signs: their individual magnitudes lie between 4B+1 and 4A, so the magnitude of their sum would be at most 4A−4B−1<=4B−1. But the six-edge boundary of the adjacent pair requires magnitude >6B. Hence all n squares share a sign. Summing the charges and bounding the exterior circulation by (2n+2)A gives exactly the claimed lower bound. For B=0 the formula is one and the zero assignment fails.

This optimizes robust nonzero circulation on every simple cycle, which suffices for robustly unique minima in every named minor. The converse is not asserted: a longer strip boundary has intermediate rungs, and a zero circulation on it need not make a minimum tie. This is a finite floor-design result, not a local descent assertion.
