# Exact signs and a gcd read from the negative cycle seam

Let h=2m≥4, and take the two weighted signed cycles of length h from the [cycle holonomy calculation](https://github.com/eliottcassidy2000/math/blob/c139d5ac3fa371d1434e7c566f636df5f47b6f69/research/koizumi-cycle-height-transfer-signed-holonomy.md). For odd n=2t+1 and d=gcd(h,n), the exact counts, including sign, are
```
Z_+(n) = (-1)^t n · 1_(d=1),
Z_-(n) = 2^(d−1).
```
In particular the negative cycle seam never returns a negative signed sum. It detects the entire odd gcd even when the positive seam sees only a zero. It has the same absolute gcd read as the finite D-type row in [Koizumi's table](https://hexagonmath.org/pdf/2612.03977v1) after squaring that row with parameter m=h: both squared D-type and negative-cycle counts are 2^(d−1).

To compute the signs, write the two shores of the cycle as m vertices each. The squared singular values of its weighted biadjacency are 4cos²θ_j, where θ_j=(j+δ)π/m for 0≤j<m and δ=0 (positive seam) or 1/2 (negative seam). Indeed the biadjacency is I plus the signed cyclic shift of length m, after arranging the marks and moving the seam. On a surviving height its signed count is (-1)^(mt) ∏_j u_n(2cosθ_j), using [the weighted transfer identity](https://github.com/eliottcassidy2000/math/blob/a96f630d441c316c352717fd70033c99f0ad7d48/research/koizumi-signed-domino-composable-height-transfer.md); u_n is even, so signed cosines can be used. Pair all nonfixed positive angles by θ↦π−θ. They give identical u_n values, hence positive products. Under the positive seam, θ=0 contributes n, and a θ=π/2 slot occurs iff m is even. Under the negative seam a θ=π/2 slot occurs iff m is odd. Such a slot contributes (-1)^t. Combining with (-1)^(mt) gives the two claimed signs. The absolute values are as in the linked holonomy computation.

The comparison to the D-type count is an equality of signed enumerations after squaring, not an asserted bijection of matching spaces. It isolates the marked bit: the same even cyclic base with one changed return sign replaces the vanishing test by a signed-count recovery of the full odd gcd.
