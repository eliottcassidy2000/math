# Exact flat test with unequal costs for whole pair-offset domains

In the [binary-cube bent anchor model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1c3217f6ab26b75aeada765a6c9f04e8a29a26d1/notes/project04-bent-anchor-thresholds-for-grouped-pair-offsets.md), each nonzero offset is one fault domain, and anchors are separate singleton domains. Instead give each offset t≠0 any nonnegative cost w(t), and each singleton any nonnegative weight a(x). This models which blocks are cheap to lose without treating their internal pair reports as independent.

For an affine flat C=x+H and a nonzero linear functional ℓ:H→F₂, write W_ℓ(H)=Σ_(t∈H:ℓ(t)=1) w(t). Let W be the sum of all offset costs. The exact weighted distance is the minimum of
```
W + a(x)                                      over names x,
W − W_ℓ(H) + Σ_(y∈x+H) a(y)                  over positive-dimensional flats and nonzero ℓ.
```
A singleton realizes the first family. For a flat use support exactly C and signs (-1)^ℓ along it. Exactly the offsets in the indicated affine half of H are silent. For the converse, take a signed difference with silent offset set S. If S is empty, one active name supplies the singleton lower bound. Otherwise H=span S preserves the support, and on any active coset the required sign reversals define a linear functional sending all t∈S to 1. Thus its silent cost is at most W_ℓ(H), while the anchors on that one coset already contribute the stated weight. Nonnegativity is essential; no other regularity of the costs is used.

## A sharp pair of anisotropic thresholds

Separate one direction by a nonzero ambient character χ. Give offset t cost u if χ(t)=0 and v if χ(t)=1, with u,v>0. Install a singleton anchor of weight a at *every* name if χ(x)=0, and none on the other half. For N≥4 the optimum is found by separating three cases.

If H⊆ker χ, then W_ℓ(H)=u|H|/2, and a coset outside ker χ can be chosen with no anchors. The largest gain is uN/4. If H is not contained in ker χ, exactly half of an H-coset lies on the anchored shore, paying a|H|/2. When ℓ=χ restricted to H the silent half consists entirely of the v offsets, for gain (v−a)|H|/2. Otherwise the two half-conditions are independent and the gain is (u+v−2a)|H|/4. Each positive gain is largest at H=V; if a gain is nonpositive, it cannot beat the unanchored singleton baseline. Therefore the exact simple expression is
```
distance = W − max(Nu/4, N(v−a)_+/2, N(u+v−2a)_+/4).
```
The transition is governed by the *orientation of a flat relative to the cheap-offset hyperplane*, not just its size. This is a correlated-report result, not a prime-wall estimate or a global section construction.
