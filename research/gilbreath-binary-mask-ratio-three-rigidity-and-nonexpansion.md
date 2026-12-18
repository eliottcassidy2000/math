# The first-hit Pascal retraction forces the ratio three

The [(3,1) all-depth Pascal normal form](https://github.com/eliottcassidy2000/math/blob/6c2a364ed004273df964362576f72ffc105d0344/research/gilbreath-three-one-pascal-normal-form-proof.md) cannot be reproduced at a different positive high-to-low ratio. For A>B>0, if all odd binary masks at every dyadic length collapse to the height-(A−B) singleton at the first occupied address, then A=3B. Conversely A=3B suffices by homogeneity. The failure already occurs at length four on the single mask (1,1,1,0).

Indeed, with that mask the initial row is (A,A,A,0,B,B,B,0). The next three rows are
```
(0,0,A,B,0,0,B)
(0,A,A−B,B,0,B)
(A,B,|A−2B|,B,B).
```
The last row is therefore (A−B, G, G, 0), with G=||A−2B|−B|. For A>B, G=0 iff A=3B. This gives two explicit nonzero output coordinates at every other ratio and an exact error size: for B<A≤2B, G=A−B; for A≥2B, G=|A−3B|.

There is also a uniform stability estimate at the special ratio. The absolute-difference map is nonexpansive at the scale of its local stencil in the following precise sense: if two inputs differ at coordinate i by at most δ_i, then after L steps they differ at i by at most Σ_j binom(L,j) δ_(i+j). But for **amplitude perturbations of a single binary mask** the specific (1,1,1,0) witness shows that relative leakage cannot generally be suppressed to second order in |A−3B|: it is already linear. Any claimed higher-order amplitude insensitivity must exploit a more restricted mask family.

Swapping the blocks is not a new ratio: reversing the tape interchanges first and last occupied addresses and reduces to the same result. Equal amplitudes are a degenerate periodic zero output. The zero-low-amplitude case also fails universality for odd masks, as the same formula shows at B=0. These are exact statements about selected binary tapes.
