# Exact three-times-dyadic coefficient budget on the seven-point Pascal family

The [seven-point nonproduct construction](https://github.com/eliottcassidy2000/math/blob/b2f58d49fb2b8b49e20991164bb29ab3794d5e30/research/hardy-gilbreath-pascal-budget-nonproduct-infinite-family.md) is **optimal**: on the initial binary interval of width n=7·2^t, with the apex equal to one and at most C=3·2^j coefficients, 0≤j≤t, the minimum unpunctured output support is exactly 3·2^(t−j). The lower bound uses only the marked product and full-cube staircase and is valid over every field. The construction below is also field independent.

Put d=2^j, s=2^(t−j), and split on the highest bit. The lower sheet has width 4ds, a full cube, and the upper has width 3ds. Let A,B be the two coefficient support counts (A+B≤3d), let u be the lower output, and let v be the upper output. The latter equals u restricted to the upper indices plus the transform of the upper coefficient sheet.

* If the upper apex is nonzero, the upper coefficients after merging the two sheets have support at most 3d. The marked product bound gives wt(v)≥s. The lower full-cube staircase with A≤3d<4d gives wt(u)≥2s. Hence the total is at least 3s.
* If the upper apex vanishes and A<2d, the lower full-cube staircase gives wt(u)≥4s, stronger than needed.
* Otherwise A≥2d implies B≤d, and the upper original coefficient sheet has nonzero constant. Its transform has support at least 3s by the marked product bound. It is the difference between the two observed sheets on the upper indices, so the union bound gives wt(u)+wt(v)≥3s.

For the witness, in the upper digits use 1−x_0−x_1 on the seven-point core. Its only nonzero output indices are 0,3,4, with values 1,−1,1. Tensor with the product of j factors (1−x_i) in the lowest t digits, leaving the other low digits free. This uses 3d coefficients and has output support 3s. In characteristic two this is Hardy's seed. The deficit after omitting the known output apex is one less if only the output side is counted; the two-edge deficit of this witness is 3d+3s−2.

More generally, on width n=4·2^t+U with 1≤U≤4·2^t and budget 3d, exactly the same two-sheet proof gives the lower bound
```
min(2s+ceil(U/(3d)), 4s, ceil(U/d)).
```
At U=3·2^t all active lower bounds agree at 3s or higher. This is a fixed-budget result on the local subset-zeta model, not a bound for consecutive primes.
