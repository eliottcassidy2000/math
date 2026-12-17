# Five coefficients hold a quarter-cube plateau, and its end is exact

Let n=h+t, h=2^r, r≥2, 0≤t<h. On the binary-index prefix [0,n−1], read a multilinear polynomial over any field with constant coefficient 1 and at most five nonzero coefficients. Its output weight is ≥h/4. Moreover **weight h/4 is possible exactly when t≤h/4**. For example the plateau lasts from width 64 through width 80 inclusive; at 81 the weight is already strictly above 16. This is the next off-dyadic budget after the [three-coefficient rule](https://github.com/eliottcassidy2000/math/blob/31cfe3bfabfbb999249a10b4c7c0327adf900c35/research/gilbreath-truncated-pascal-exact-three-coefficient-uncertainty.md).

## Full-cube rigidity at budget five

On a full r-cube with at most five terms, equality in the [h/4 staircase bound](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) occurs **only** for the products of two distinct factors (1−x_i). At r=2, support one and value 1 at the origin force their product. For induction write F=A+x_e B, splitting the highest variable. Write C_A,C_B for term counts, with C_A+C_B≤5.

* If the upper constant does not cancel, both A and A+B have a nonzero constant and at most five terms. The lower and upper half each need h/8 values. Equality forces both to be normalized products of two factors by induction (divide by each constant as needed). Since C_A=4, B has at most one term. Two different such product supports differ in at least two indices, so their supports cannot differ. In their common support of size four, proportional products either agree everywhere or differ everywhere. Consequently B=0.
* If the upper constant cancels, B has nonzero constant. If C_A≤2, the lower half alone has support ≥h/4, so equality forces A+B identically zero. If C_A≥3, then C_B≤2. If C_B=1, B is constant and has weight h/2, larger than the combined output weight h/4, impossible because B is the difference between the two output halves. Thus C_B=2 and C_A≤3; now the lower half still has weight at least h/4 by the full staircase, forcing A+B=0 again. In either case F=(1−x_e)A, and A has two terms and output weight h/4. A=1−x_i is the only form with this weight: its monomial must vanish on exactly half the lower cube after the subtraction.

This shows that the fifth term cannot give a new full-cube extremizer, though it can change what happens on a truncated extension.

## The extra prefix

Now split at the bit of value h. The lower cube already contributes at least h/4. To achieve equality the lower polynomial must be one of the above products and all t upper values must vanish. There is room for at most one upper coefficient. If t>0, vanishing at the first upper index forces that coefficient to be the bare highest variable with value −1. The upper values are therefore the lower product minus one. The product remains identically one exactly until the first index whose binary expansion uses either chosen bit. The latest possible first change is at h/4, obtained by choosing the two highest lower bits. This gives the exact cutoff, including attainment and necessity.

The proof separates a fixed apex, a complete lower sheet, and a repair that can only spend one coefficient on the incomplete upper sheet. Those are the same retained-mark principles as the Pascal guard, the Ferrers sheet split, and the allocation-versus-support distinction. This is a local subset-zeta statement; it implies no result on actual prime gaps.
