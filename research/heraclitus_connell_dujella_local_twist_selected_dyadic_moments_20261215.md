# Choosing a quadratic twist locally changes the dyadic moment threshold

Let E be [the first Connell–Dujella curve](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html). At each good odd prime p choose the smaller 2-primary order of E/F_p and its *nonsquare local quadratic twist*. Denote that order by W_*(p) and its log-base-two by L_*(p). This is not the same as fixing the global twist by −1: that global twist is trivial at primes p≡1 mod 4. The two local matrices are F−I and F+I at every good p.

Use the [certified maximal marked image](https://github.com/eliottcassidy2000/math/blob/2303759be590168a9ed4aa2549ce68185e74b10b/research/connell-dujella-maximal-two-adic-image-via-three-isogenies.md) and the [joint curve/twist Smith law](https://github.com/eliottcassidy2000/math/blob/b3d029673a4e556ab0a6a8a127984ecd0a2791967/research/connell-dujella-quadratic-twist-and-extension-joint-smith-law.md). If p≡1 mod 4 then F+I has exponents (1,1), so L_*=2. If p≡3 mod 4 the pair of sizes has logs 1+f and 1+f'; on averaging this determinant class the two larger exponents are independent geometric tails beginning at three and two respectively. At fixed determinant they need not be independent. In natural prime density this gives
```
P(L_*=2) = 1/2,
P(L_*=3) = 1/4,
P(L_*≥n) = 2^(6−2n)   for n≥4.
```
Indeed the two tails at f,f'≥n−1 multiply conditionally on the 3 mod 4 class to 2^(3−(n−1)) 2^(2−(n−1)). After multiplying by 1/2 the formula follows. The limiting probability generating function is
```
G(z) = z²/2 + z³/4 + 3z⁴/[16(1−z/4)]  (|z|<4).
```
The Haar moments are finite exactly for theta<2 when evaluating z=2^theta, whereas [one fixed curve](https://github.com/eliottcassidy2000/math/blob/02ea324b4f86f7433aefd4c5515cba0f6a4daa8c/research/connell-dujella-dyadic-moment-spectrum-conditional-growing-caps.md) has threshold one. In particular G(2)=10 and G'(1)=17/6. Fixed-depth Chebotarev alone gives liminf of the local-selected actual first moment at least 10, not convergence to 10.

## Unconditional convergence at every theta<1, and of all log moments

From the fixed-determinant joint law in the 3 mod 4 class,
```
min(f,f') ≤ v₂(p+1),
```
because the defining dyadic coordinates differ by p+1; their valuations cannot both exceed its valuation. Thus L_*≤1+v₂(p+1) there, and is constant in the other class. For any 0<theta<1 we can dominate the tails by the actual prime average of 2^(theta*v₂(p+1)).

For 2^j≤sqrt X, the [Montgomery–Vaughan Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) gives # {p≤X: p≡−1 mod 2^j} / pi(X) ≪ 2^(-j), uniformly in that range. Thus summing the weighted tail from j≥J costs O_theta(2^{-(1−theta)J}). For 2^j>sqrt X use the integer count X/2^j+1, up to j≤log₂(X+1). Dividing the weighted sum by pi(X) gives O_theta(log X * (X^{(theta−1)/2}+X^{theta−1})), which tends to zero. This proves uniform integrability. Negative moments are bounded, and the zeroth is trivial. Therefore for every theta<1 the actual prime mean of W_*^theta converges to G(2^theta). Every fixed positive power of L_* likewise converges: its tail is dominated by a smaller exponential moment. In particular the actual mean of log₂ W_* is **17/6, unconditionally**.

For theta≥2 the actual means diverge by arbitrarily large fixed truncations and Chebotarev. For 1≤theta<2 the Haar model is finite; actual convergence does not follow from this determinant estimate. Do not read G(2) as an unconditional mean at theta=1.

## A finite menu of global twists cannot imitate the threshold change

Fix any finite list of rational twist parameters and allow the chooser to inspect p before picking the smallest of their 2-primary orders. Let K/Q be their multiquadratic compositum. The primes splitting completely in K make every such twist identical to E locally. Let L/Q be the full dyadic division tower. Since K∩L is finite, for some N≥3 it is contained in Q(E[2^N]). On the positive-density event of splitting in K and F≡I mod 2^N, fixed finite-level Chebotarev makes M=(F−I)/2^N uniform in Mat₂(Z₂), for each dyadic truncation: the full principal congruence subgroup lies in the marked image and is compatible with the identity on K. Its rank-one stratum M≡diag(1,0) mod 2 has positive relative measure. On that stratum the determinant is an affine function with unit coefficient of the lower-right entry, so its valuation has a geometric tail. The order selected from the whole menu is still 2^(2N+v₂(det M)) on this event. Its theta-moment is infinite for theta≥1, and fixed finite truncations give divergence of the actual means for every such theta. This is an obstruction to replacing a different local nonsquare at each p by finitely many fixed global twists. It does not preclude other schemes that change the curve with p.

## Finite arithmetic check

[Point counts](heraclitus_connell_dujella_local_twist_counts_20261215.js) verify the local determinant domination and q≡1 mod 4 branch directly at 2,253 good odd primes through 20,000. The observed log mean is 6400/2253 and the order mean is 22884/2253. This check uses F and −F rather than assuming that a single global twist by −1 changes every reduction. It is consistent with the fixed-precision law but does not settle the open first-moment passage.