# The ramified Pollock density has an exact slope and leading moment constant

[Gauss](https://github.com/eliottcassidy2000/math/blob/09fb9f9d108c70bb2e46157c8a050132255d511d/research/gauss-pollock-ramified-norm-collision-moments.md) proved linear high-moment growth at 3, in contrast with the [quadratic split-prime growth](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md). The exact marked ramified profile is, uniformly in the modulus and both coordinates,
```
D_k(h,v) = (2/3)[ n + max(n/3,n−2m) ] + O(1),
m=min(v_3(h),k), n=min(v_3(v),k).
```
Here V=a(N−19a²+8ha−h²) with the marked norm N=x²+3y² and a,x,y uniformly sampled mod 3^k; D_k=3^k Pr(V=v | h). The error is bounded by an absolute constant. In particular
```
lim_{r→∞} (sup_k ||D_k||_r)/r = 4/(3e log 3)
```
for the joint uniform (h,v) norm. Forgetting the registration digit leaves exactly the same leading constant.

## Count which term controls each center layer

A center a of valuation t>n cannot contribute. For t<k with t≤n the center layer has mass (2/3)3^(−t). Scaling the norm by a multiplies its density by 3^t; thus the contribution is 2/3 times the average of the marked norm density at the forced value B=19a²−8ha+h²+v/a modulo 3^(k−t). Gauss's norm density is 2 on nonzero residues whose leading ternary digit is 1, 0 when it is 2, and 1 at zero. The center a=0 contributes exactly 1 when v=0.

Put f(t)=t+2 min(t,m). Away from t=m, the quadratic part of B has valuation 2 min(t,m), with leading unit 1: if t<m, 19a² dominates; if t>m, h² dominates.

* If f(t)<n, this quadratic term beats the target term, survives the modulus, and contributes 4/3.
* If f(t)>n and n<k, the target term dominates. As the unit part of a varies, its leading digit is equally often 1 and 2, giving average density 1 and a contribution of 2/3.
* If f(t)>n=k, the forced value is zero mod 3^(k−t), also contributing 2/3.

The remaining strata t=m and f(t)=n are at most two cases (f is increasing), and each contributes at most 4/3. Counting the t with f(t)<n gives n/3+O(1) if n≤3m, and n−2m+O(1) otherwise. This proves the profile, including the zero residue by the explicit a=0 contribution. For h=0 throughout the marked row the slope is 8/9 instead of 4/3; for h a unit the slope is 4/3.

## Leading moments and registration

The truncated valuation n has distribution min(G,k) where Pr(G≥j)=3^(−j). If E is exponential of rate log 3, G has the law of floor(E), so ||G||_r/r→1/(e log 3) by the gamma integral and Stirling. Use the uniform upper bound D_k≤(4/3)n+O(1). For a lower bound restrict to unit h (uniform mass 2/3) and let k grow, using the unit-row slope. The constant factor (2/3)^(1/r) tends to one. This proves the exact limit; the same reasoning gives 8/(9e log 3) for the single marked row h=0.

For the native T-coordinate the three registration choices translate the discrepancy by multiples of 3^(k−1). Minkowski gives the same upper bound for their average. On unit h and any n<k−1 the translated v's have the same valuation, so *every* translate has the same leading 4n/3 plus bounded error. Taking k arbitrarily large before the moment limit yields the same lower constant. This avoids the multiplicative loss from using just one of the three translates.

All of this is about sampled congruence data. It neither asserts existence at a fixed integer height nor makes a claim about the other primes.

## The same profile at odd inert primes

Combine [Euler's inert norm law](https://github.com/eliottcassidy2000/math/blob/f8ae765740c4175fc59055ff06f9843974cf6d67/research/euler-pollock-inert-norm-collision-moments.md) with the same center count. Put w=1−1/p². A quadratic-dominated layer f(t)<n and t≠m gives the full w: the forced norm valuation is even. In a target-dominated layer f(t)>n and n<k, the norm valuation is n−t, so the coefficient is w or 0 according to parity. For n=k and f(t)>k the norm is exactly zero modulo p^(k−t); the layer contributes (1−1/p) or (1−1/p)/p according to parity of k−t. Both parity alternations have mean w/2 on any consecutive run, up to a bounded total error. As before the equality and t=m layers contribute O(1). Therefore uniformly in k,h,v,
```
D_k(h,v) = (w/2)[n+max(n/3,n−2m)] + O(1),
lim_(r→∞) sup_k ||D_k||_r/r = w/(e log p).
```
Here m,n are truncated p-valuations and the norm in the limit is joint. The fixed h=0 row has leading moment constant 2w/(3e log p). At v=0 and unit h every t<k gives the full w, including t=0 because the quadratic 19a²−8ha+h² has discriminant −12 and no root mod an inert prime. The exact peak is therefore 1+w k. At 3 the analogous exact peak is [Gauss's 1+4k/3 for k≥2](https://github.com/eliottcassidy2000/math/blob/d77a8426a837e53c7204c0abfa5c21c76d35a140/research/gauss-pollock-ramified-norm-collision-moments.md#exact-pointwise-peak-before-forgetting-registration). The profile describes the regions between these peak rows.
