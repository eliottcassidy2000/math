# A Sierpiński law for the two ramp lengths

The [exact split count](lagrange-gilbreath-triangular-ramp-split-moments.md) and [Euclid's moment tilt](https://github.com/eliottcassidy2000/abstract-structures/blob/8cdff08421befccfc1b2c64490d72bf705274041/abstract-concepts/gilbreath-two-low-split-moment-tilts-and-typical-depth.md) describe how often a given depth is seen. Here we keep **both lengths**. Sample an oriented passing split (n,L,R) uniformly from the dyadic depth block 2^k≤n<2^(k+1). The pair (L,R)/2^k tends in law to
```
E + Σ_(j≥1) 2^(−j) Z_j,
```
where E is (1,0) or (0,1) with probability 1/2, and Z_j are independent and uniform on {(0,0),(1,0),(0,1)}, also independent of E. This is the triangular Sierpiński digit measure translated to the side receiving the leading depth bit.

## Why the Lucas gate does not bias the upper digits

Set m=n−1. Swap the two all-ones block endpoints, whose passing counts are both zero, so that m has fixed leading bit 2^k. A passing split has exactly one active Lucas marker. First take those whose active one is the left i=L−1. Put x=i and y=m−i. The candidate pairs have disjoint binary digits, x & y=0. Conversely a candidate yields a left-active split if y≥3 and x+3 is not a submask of m, equivalently (x+3) & (y−3)≠0. The ramp lengths are (x+1,y−2).

Before acceptance, the uniform candidate law gives exactly the three independent bit choices for all k lower positions, and equally assigns the leading bit to either side. If the low ℓ digits of x can absorb +3 and those of y can absorb −3 without spilling, the acceptance test is decided on those low digits alone. The spill probability is O((2/3)^ℓ): it requires x_low≥2^ℓ−3 or y_low≤2, each forcing nearly all the corresponding digits. The acceptance probability tends to 2/3 by the exact split count (there are 2·3^k candidates and half the passing orientations are left active). Thus for fixed J the joint law of the leading bit and the next J upper digit pairs differs from the independent law by O((2/3)^(k−J)), using ℓ=k−J. Reflection bijects the other active direction with this one. The limiting independent law is symmetric, and the offsets +1 and −2 vanish after scaling. This proves the asserted law.

## Exact near-balance frequency

The smaller arm always lies on the side without the leading bit in the limit, so its mean scaled length is 1/3 and variance 2/27. The absolute arm imbalance Δ has the law
```
Δ = Σ_(j≥1) 2^(−j) D_j,   D_j uniform on {0,1,2}.
```
Each place contributes 0 if assigned to the shorter side, 1 if unused, and 2 if assigned to the longer side. This law has no atoms: condition on which positions have digit 1, and the infinitely many other digits give independent fair binary digits (after the factor of two); two binary expansions at a dyadic endpoint cannot create an atom. Symmetry gives P(Δ≤1)=1/2. For 0<x≤1/2 the first digit must be zero except on a null boundary, so F(x)=F(2x)/3. Consequently
```
lim_(k→∞) P(|L−R| ≤ 2^(k−r)) = 1/(2·3^r),  r=0,1,2,…
```
and F(x) is of order x^(log₂ 3) near zero with an exact dyadic scaling factor. For example the asymptotic fraction within a quarter of the block scale is 1/18. A direct enumeration at k=11 gave 0.0565446 and mean scaled shorter arm 0.3383985, compared with the limits 1/18 and 1/3.

These draws are uniformly weighted chart splits, not uniformly weighted depths, local starts, or actual prime runs.
