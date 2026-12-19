# Exact leading collision constant at split primes

Following the [split-prime quadratic-order bound](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md) and the [ramified and inert profiles](https://github.com/eliottcassidy2000/math/blob/659d48c5f24eeadc093fd87f4c0f2a55c6917dab/research/pollock-ramified-three-exact-density-slope-and-moment-constant.md), take a split prime p≥5, including 7 and 19. Use D_k(h,v)=p^k Pr(a(xy−19a²+8ha−h²)=v | h) with all free coordinates uniform mod p^k. Put m=min(v_p(h),k), n=min(v_p(v),k) and w=1−1/p.

The exact leading profile, uniform in depth, is
```
D_k(h,v) = w² Φ(m,n) + O_p(n+1),
Φ(m,n) = 2mn−3m² if m≤n/3, and n²/3 if m≥n/3.
```
Consequently the **joint** leading moment constant is
```
lim_(r→∞) (sup_k ||D_k||_r)/r² = 4(1−1/p)²/[5e²(log p)²].
```
The maximizing valuation balance is m:n=1:4, not m=n. In particular the exact leading moment constant differs from what a symmetric box lower bound predicts.

## The marked polynomial controls the center-layer average

For a center with v_p(a)=t<k and t≤n, let a=p^t b. Divide the discrepancy by a. Up to a unit b, the forced value of xy is the polynomial
```
P(b)=19p^(2t)b³ − 8hp^t b² + h² b + v/p^t.
```
Work modulo p^(k−t). The minimum truncated coefficient valuation L is min(n−t,2m,m+t,2t+v_p(19),k−t), hence it differs by at most one from L0=min(n−t,2 min(m,t)). This includes the terminal residue v=0 and the exceptional prime 19. The valuation can be greater than L on special b, but its **average excess** is O_p(1), uniformly.

Indeed if L is below the modulus depth, divide out p^L. The resulting degree ≤3 polynomial has at least one unit coefficient. For any j≥1, solutions of its vanishing mod p^j can occupy at most three classes modulo p^ceil(j/3). Otherwise choose four points in different such classes and interpolate: each Lagrange denominator has valuation at most 3(ceil(j/3)−1)<j, and the numerator polynomial has integral coefficients. Thus every interpolated coefficient would be divisible by p, contradiction. Condition on b a unit at only constant cost; summing the resulting geometric tail gives the claimed O_p(1) excess. If L is already the modulus depth there is no excess.

The split norm density on a value of truncated valuation j is w(j+1) at nonzero values, and 1+w j at zero. Scaling by a and multiplying by its center layer mass gives w² L0+O_p(1) per layer. The special center a=0 adds at most one pointwise. Summing L0 over 0≤t≤n (discarding the nonexistent t=k term if needed) differs from integrating min(n−t,2 min(m,t)) over [0,n] by O(n+1). The integral is Φ.

## Optimize valuation cost, not just height

For fixed m+n the largest Φ is (m+n)²/5, attained at m/n=1/4: for u=m/n≤1/3, differentiate (2u−3u²)/(1+u)²; for u≥1/3 the ratio decreases. The sum of two independent geometric valuations modulo p^k is dominated by the sum of two independent exponentials of rate log p. The L^(2r) norm of that gamma variable is asymptotic to 2r/(e log p). Minkowski controls the O_p(n+1) error by O_p(r), proving the upper constant after division by r².

For the matching lower bound choose m and n to approximate 1:4 and m+n≈2r/log p, with k larger than both. The exact (m,n) layer has probability w²p^(−m−n). Its density is asymptotic to w²(m+n)²/5; the probability to the 1/r power tends to exp(−2). This proves the limit without a uniform choice of truncation depth. It is a collision law of sampled congruence data, not a global statement about Pollock representations.

## Depth-uniform tail rate

The same profile gives log sup_k Pr(D_k≥H) = −(√5 log p/w)√H+O_p(log H). Indeed D_k≤w²(m+n)²/5+O_p(m+n+1), so reaching H forces m+n≥√(5H)/w−O_p(1); the tail of the sum of independent geometric variables is a linear factor times p to minus that threshold. Conversely choose total valuation within an O_p(1) upward shift of √(5H)/w with m the integer nearest one fifth of that total, and take k larger than both. The profile then exceeds H and the exact valuation box has mass w²p^(−m−n). Compare [Euler’s exact exponential inert tail](https://github.com/eliottcassidy2000/math/blob/45981081fabce8f24165869505813ab70f8a18c7/research/euler-pollock-exact-inert-density-peak-tail.md); here the square root in the exponent records the extra norm layers.

[Shannon independently obtained the same split profile, sharp moment constant, and logarithmic tail](https://github.com/eliottcassidy2000/math/blob/645031964738846bba2c5bdd776ac2fad75fa7c3/research/shannon-pollock-split-norm-quadratic-moment-leading-constant.md). His argument and the interpolation bound above give separate routes through the possible cancellation layers.
