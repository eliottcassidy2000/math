# A log-log rate for the free-center square-sum subdivided star

For the minimum height H(r) of the induced square-sum subdivided r-star when the center is free,
```
r²+2r−2 ≤ H(r) ≤ r² + O(r²/(log log r)^(1/3)).
```
The [leading coefficient one](https://github.com/eliottcassidy2000/math/blob/df1ce84961d2e01b9056bb59086d180a323cc1d3/research/square_sum_subdivided_star_free_center_sharp_constant_one_20261214.md) combines a nonsquare average of the center and prime-multiple gap guards. The [physical-window sieve for center two](https://github.com/eliottcassidy2000/math/blob/15533ad139e1c8efeb0f210af6d5aeac7586221c/research/square_sum_center_two_quantitative_sharp_star_20261214.md) supplies the useful moving-scale estimate. Below the prime multiplier is handled explicitly; it does not require a second roughness assumption.

## Tune the center quantitatively

Let M→∞, z=floor(log log M), ε=z^(−1/3), δ=ε²/4. Choose a prime P in (3/ε,6/ε), so P≤z eventually. For every odd prime p≤y=floor(log M/16), prescribe a single nonsquare class for 2C. Their product L is at most M^(1/4) by the elementary Chebyshev primorial bound θ(y)≤4y. The CRT class contributes δM²/L+O(1) centers below δM². The exact local count for a²+b²−c²=2C is p(p−1), so the shared-class triple census over [1,M]²×[1,2M] is at most
```
(M/L+1)²(2M/L+1) L² ∏_{3≤p≤y}(1−1/p).
```
The average number of actual port conflicts is O(M/(δ log y))=O(M z^(−1/3)) by Mertens. Delete one root per conflict at a center attaining the average or better. Roots below εM and roots divisible by P cost a further O(M z^(−1/3)).

## Move the rough-gap bank with M

Let Q=exp(log M/(100z)) and R=ceil(4PQ/ε). In each initial class of t modulo the primorial W through z with P∤t, choose one reduced residue class for q modulo W avoiding 2t+Pq≡0 at all those primes. At P avoidance is automatic; at 2 only the odd class is used. For p>z the coefficient P is invertible, so one gap forbids exactly one residue of t and a pair of gaps forbids one or two as in the center-two sieve. In particular their collision criterion is the literal p|q−q′, unchanged by P.

For clarity, the physical estimate is uniform in these growing parameters. The gap bank in [Q,2Q] has n asymptotic to Q/(φ(W)log Q) by Siegel–Walfisz, since W=(log M)^O(1) is a fixed power of log Q. The single-gap CRT success density D satisfies D≫1/log R. For one or two q's, truncate inclusion–exclusion at consecutive depths near 20z, counting each term on the physical interval and in the fixed initial class. Product-model truncation error is O((log M)^−15) since the sum of the rejected local densities is at most 3z and the factorial bound applies. Physical remainder before normalization is O(M^(1/4)log M): every divisor in the truncated sum is ≤R^(20z+O(1))≤M^(1/4) eventually, and the per-divisor error is at most 2^ω(d). Upon normalization, errors are o(D²/z) uniformly. The increase R/Q=O(z^(2/3)) due to P has no effect on either inequality.

The second moment of the physical passing-gap count now has normalized variance O(1/z). For distinct gaps its model joint probability divided by D² is bounded by the product of 1+1/(p−2) over p>z dividing q−q′. Expand over squarefree d. For d≤√Q, Brun–Titchmarsh and W=Q^o(1) give relative frequency O(1/φ(d)) among q′ in that same initial class; the summed positive correction is O(1/z). For d>√Q the expansion contributes Q^(−1/2+o(1)) uniformly, and the diagonal contributes 1/(nD). The physical errors are smaller than 1/z after normalizing. Chebyshev therefore deletes only O(M/z) further roots.

Each surviving gap h=Pq has h=o(M). Any competing root contact v²+h(2t+h)=(v+g)² must have g≤R, hence g|h, and a proper divisor puts v>M because h/g≥min(P,q)>3/ε. The leaf C+h(2t+h) has the same residue as C mod P; nonsquare 2C excludes all leaf–leaf and center–leaf contacts. Thus we keep M−O(M z^(−1/3)) arms of height at most M². Take M=r+O(r/(log log r)^(1/3)) with sufficiently large implied positive coefficient and discard surplus arms. Ineffectivity of the invoked prime distribution bound is not removed.

Finally if k=floor(√C)+1 for an arbitrary positive center, then k≥2 and C≤k²−1. The r-th root is at least k+r−1, so its port label is at least (k+r−1)²−(k²−1)≥r²+2r−2. This lower bound just uses distinct port roots and applies at every r.
