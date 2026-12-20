# The diverging signed-seam variation has the original digit law as its spatial limit

The [signed census](https://github.com/eliottcassidy2000/math/blob/bebfc0c8b6cce5c62dd6a2df9c861316056fa526/research/erdos-omission-four-label-signed-seam-census-and-variation.md) gives zero net charge and total variation growing as (16/3)(4/3)^n. The variation does not drift toward the exactly balanced accumulation points. Normalize the absolute charges at prefix depth n to a probability P_n, placing each at the midpoint of its marked prefix cell in [0,2]. Then P_n converges to the **original four-label digit law μ**, and its Wasserstein-1 distance from μ is Θ(2^(-n)).

Let x be the carry row on a marked prefix, D the signed column, T=M_0+M_1 and w=(3,1,2,2,1,3)^T, so μ(I_x)=xw/(4·8^l) at prefix depth l. First use the default last-bit signed amplitude (2b−1)xD in place of |xD|. Its aggregate difference from |xD| is O(4^n) by the four exceptional words in the signed census. After dividing by 8^n this is O(2^(-n)), even when tested on the full histogram of coarser cells. For the default amplitudes the exact total on descendants of I_x, before division, is x T^(n−l−1) v, where

```
v = (M_1−M_0)D = (−8,24,28,28,24,−8)^T
v = (32/3) w + v_2,       T w=8w,  T v_2=2v_2.
```

The two eigenvector identities are direct products of the six-state matrices. Hence the default descendant amplitude divided by 8^n equals (16/3) μ(I_x) plus a signed error bounded by C 4^(-(n−l)) μ(I_x), uniformly for l<n (use |v_2|≤Cw coordinatewise). Renormalizing P_n gives the following coarser histogram L¹ bound, including the global signed-census correction:

```
Σ_(depth l cells) |P_n(I)−μ(I)| = O(4^(-(n−l)) + 2^(-n)).
```

For Wasserstein distance, approximate a 1-Lipschitz test successively by constants on the dyadic cells. Each refinement increment is O(2^(-l)) on its new cells. Sum the preceding histogram bound on these increments up to l=n−1, then use the O(2^(-n)) uniform discretization error. This yields O(2^(-n)), not just a two-scale estimate. For the lower bound, use distance to the entire midpoint grid as a 1-Lipschitz function. Under any of the six conditional suffix laws there is positive expected distance from the midpoint of the unit cell: the laws have no atoms, as in the [carry construction](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md). The minimum of the six positive expectations is positive. Rescaling each marked cell gives Ω(2^(-n)).

This is a spatial statement about absolute variation, not a finite signed Borel realization of the underlying charge and not either unrestricted Erdős problem.
