# A linear offset grid for translated sparse heat inversion

In the square-port ensemble with actual replacement blocks, let B≥3 bound the surviving fixed weight at one phase and M≥1 bound the growing lcm G. There is an explicit single critical time and a uniform grid of **8MB offsets** of one marked coordinate that separate all distinct reduced signatures by exp(−O(B)). This improves the sample count O(M B^(5/2)) in the [Fejér-window theorem](https://github.com/eliottcassidy2000/math/commit/07eab3f0780152127a0ce84902c6e40631efb9d1), while keeping the exponential precision scale. The key is to kill whole **periods** before separating nearby rational frequencies. Genuine growth aliases are unchanged.

The actual ensemble matters: each occupied reduced conductor d costs at least d in surviving fixed weight, because its coefficient is a sum of sizes of original blocks divisible by d. Equivalently the proof also applies to abstract arrays satisfying this occupied-conductor budget. Merely bounding every conductor by B without charging it does not suffice for this argument.

## A short difference filter isolates one period

For two candidates with the same G define L(m)=log A_m−log A'_m on the surviving axis j=Gm, where A_m is the pre-Gaussian coefficient. Write L=Σ_d g_d, with g_d periodic of period d and only nonzero coefficient differences retained. The sum of the distinct d in this difference is at most 2B. Choose an active k maximal under divisibility. The [primitive mode estimate](https://github.com/eliottcassidy2000/math/commit/07eab3f0780152127a0ce84902c6e40631efb9d1) says some primitive Fourier coefficient of g_k has magnitude >1/6: its first harmonic from a largest integer phase-weight difference dominates the sum of higher harmonics. This is an estimate for the periodic component itself.

Let T be the shift by one and use
```
P(T) = ∏_(d≠k, active) (T^d−1).
```
It annihilates every component except g_k. On the selected primitive k-frequency each factor has absolute value at least 4/k, since no d in the product is divisible by k. If r is the number of factors, the filtered k-periodic sequence therefore has some value at m∈{0,…,k−1} of magnitude > (4/k)^r/6. The coefficient ℓ¹ norm of P is at most 2^r, and its largest shift is Σ_(d≠k)d. Hence some m<2B satisfies
```
|L(m)| > (2/k)^r/6 .
```
Also r≤√(2B), because the distinct odd positive conductors are at least 3,5,… . On the relevant log interval exponentiation has derivative at least 3^(−B). Taking
```
U = 6 · 3^B · (B/2)^ceil(sqrt(2B)),
```
there is a witness m<2B with |A_m−A'_m|≥U^(−1). This uses a conductor-dependent filter only to **prove** a separation in one common window; the experimental offsets do not depend on the candidates.

## One time and linear-size grid

Let H=2MB and choose the critical time τ so that the Gaussian multiplier is exp[−(log U) j²/H²] on mode j (in the square-port convention α=2π²τ/3). Sample the profile at ℓ/K, ℓ=0,…,K−1, with K=4H=8MB. For equal G the witness above lies at |j|=Gm<H, so the damped Fourier difference has magnitude at least U^(−2). For unequal G take j=min(G,G′): it survives in only one profile (the larger lcm cannot divide the smaller), its pre-Gaussian coefficient is at least 3^(−B)≥U^(−1), and it lies below H too. The same damped bound follows.

At j the grid Fourier coefficient aliases modes j+qK. Their additional total contribution to the difference is at most 2Σ_(q≥1) U^(−9q²) ≤ 3U^(−9), because each unscaled coefficient of either profile is in [0,1] and |j+qK|≥3|q|H. Thus the grid Fourier difference is ≥(1/2)U^(−2), and at least one physical offset differs by that much. A nearest-finite-profile classifier separates the candidates under uniform error <(1/4)U^(−2). Because log U = B log 3+O(sqrt(B) log B), the required precision is exp(−O(B)). The same framework lets one trade a larger fixed multiplier in the grid size for less Gaussian attenuation; it is not a claim of polynomial precision or of optimal sample size.

This finite read differs from both the [unshifted primitive-divisor inverse](https://github.com/eliottcassidy2000/math/commit/af68c2974d9d6d606d8bf6a2755f08382087ff98) and exact relative phase registration across several primes. It is an observation budget inside a single translated limiting profile, not a construction of absolute gluing.
