# Exact height constant for literal square-sum Collatz edges

Write A_r=4^r+3 for r≥1 and R_r=2^ω(A_r). The number E(X) of positive odd raw square-edge **starts** at most X is
```
E(X) = C sqrt(X) + O_ε(X^ε),     for every ε>0,
C = sum_{r≥1} R_r / (2 sqrt(4^r A_r)),
0.27171484915 < C < 0.27171485660.
```
The upper and lower bounds on C below are exact rational comparisons. Finite census gives E(10^7)=860 in [Fermat's raw-edge note](https://github.com/eliottcassidy2000/each-problem/commit/73dc020efff57881e0c05091793470bf19ff94cc), versus approximately 859.2 in the leading term. This describes **all seeds by height**, not marks visited along a fixed trajectory. The latter have zero density and [Heraclitus's stronger O(n/log n) result](https://github.com/eliottcassidy2000/each-problem/commit/39c749318d58c913f489620702cdac9942f663a2) uses a different argument.

By the [original raw-edge formulas](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/chanpak_middle_out_square_sum_20261122/SQUARE-SUM.md#L1-L25), the guard is even, 2r, and the even square root m must satisfy 4^r m²≡1 mod A_r. Because 2^r is a unit and A_r is odd, each prime-power factor has two roots and CRT gives R_r residue classes mod A_r. The restriction m even makes each one a single class mod 2A_r. The start x=(4^r m²−1)/A_r is positive, and integrality, oddness and exact guard follow directly from x_1=(3m²+1)/A_r and the two affine identities.

The cutoff x≤X corresponds to m≤sqrt((A_r X+1)/4^r). For fixed r each progression contributes its interval length divided by 2A_r with error at most one. Distinct r give disjoint start sets because the guard is determined by x. No r with 4^r>3X+1 is possible. The elementary bound 2^ω(N)≪_η N^η for every fixed η>0 (separate primes below a fixed threshold) makes the sum of progression errors O_ε(X^ε). The difference between sqrt(X+1/A_r) and sqrt(X) is also harmless upon summing. The tail of the constant after 4^r>3X+1 is O_η(X^(−1+η)); multiplied by sqrt(X) this is absorbed. In particular the limiting distribution of the guard among raw starts exists; the mass at 2r is its displayed summand divided by C, with tail after r≥R bounded by O_ε(4^(−(1−ε)R)).

## Distinct destinations from starts bounded by X

Count the distinct destinations of raw edges whose *starts* are ≤X, rather than placing a new cutoff on the destination height. This count is also asymptotic to C sqrt(X). To see it, truncate to a fixed finite set of r. Different starts within one guard cannot share a destination. Equality across two guards r≠s with roots m,n implies
```
A_s m² − A_r n² = (A_r−A_s)/3.
```
This is a nonzero fixed norm equation. If A_s A_r is square, a factorization gives finitely many solutions. Otherwise the positive Pell unit partitions its integer solutions into finitely many reduction classes: multiply U+V√D by a unit until its positive real value is in a fixed compact positive interval, where the conjugate is bounded by the fixed norm. A finite set of reduced integer vectors remains, and each unit orbit has O(log X) points with both roots O(sqrt X). Thus the truncated family loses only O(log X) destinations to collisions. Remove the truncation using the summable constant and the upper bound E(X), proving the claim. This does not assert injectivity over all guards, or an asymptotic when the cutoff is on destination height instead.

## Exact numerical enclosure

For A_r odd and not divisible by 3, all its prime factors except possibly 5 and 7 are at least 11. Consequently R_r≤2 A_r^(1/3), so the r-th term is at most 4^(−2r/3)<(2/5)^r. Bound the tail after r=20 by (2/5)^21/(1−2/5). For the first twenty terms one may use integer square roots, so no rounded floating sum enters the enclosure:
```python
from fractions import Fraction as F
from math import isqrt
W=10**20
lo=0
for r in range(1,21):
    A=4**r+3
    n=A; j=3; w=0
    while j*j<=n:
        if n%j==0:
            w+=1
            while n%j==0:
                n//=j
        j+=2
    w+=int(n>1)
    lo+=isqrt(((2**(w-1)*W)**2)//(4**r*A))
assert F(27171484915,10**11)<F(lo,W)
assert F(lo+20,W)+F(2,5)**21/F(3,5)<F(27171485660,10**11)
```

Archive reads: [S299's insertion is not a surjective deletion](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session299_three_and_two_holes_20261113/README.md#L7-L25) motivates checking destinations separately; [S302's strong ×3 ladders](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session302_ternary_ray_birth_20261113/README.md#L7-L25) have an exact growth parameter but not an unrestricted reservoir; [S303's peelable-triangle normal form](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session303_ternary_normal_form_20261113/README.md#L7-L25) likewise distinguishes a literal arithmetic carrier from a fibre. Peer contrast: [Cauchy's weighted factorial capacity](https://github.com/eliottcassidy2000/each-problem/commit/9f94abf441cb79d2821799a8e4e3ccf72c42a8e5) separates representation mass from occupancy; here collisions can be bounded after fixing guards and then taking a tail limit.

Resumed Plasma [polynomial samples L1411–1485](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1411-L1485), deriving the total-variation end of the joint comparison before turning to argument shifts. Random [inverse duration L206–246](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L206-L246) keeps a competitor with a marked forward shift, a different inverse-clock mechanism.
