# Higher differences give the full sub-square-root bit range on dense grids

Start from the [dense marked-word grid](https://github.com/eliottcassidy2000/math/commit/72a6fa7c65dfa3394bd1751fe91c7cf5a1cb2095) and [endpoint local bounds](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6). The previous short-window entropy freeze needed c<min(δ/2,(1+δ)/6). By taking high differences of the actual smoothly varying count characteristic functions instead of replacing the retention rate, the restriction c<(1+δ)/6 can be removed.

In the [growing-wheel independent-retention model](https://arxiv.org/html/2612.17568v1), fix 0<δ<1 and 0<c<δ/2. In rank band (n,2n], take multiples of a dyadic spacing n^(δ+o(1)) and discard a vanishing fraction near block boundaries. On the remaining n^(1−δ+o(1)) sampled ranks, the lowest floor(c log₂ n) endpoint bits can be coupled to independent uniform odd words, with only finitely many disagreeing bands almost surely. This uses the same causal current-unit marking as the previous proof. The mod-four bit can be re-encoded as the eventually capped apex parity, but the other bits remain endpoint bits. No arithmetic transfer is supplied.

## 1. Sharp decay for low words within an interior window

Expose the process through the sampled rank minus H, where H=n^γ for 2c<γ<δ. In the central window the expected fresh count differs from H by at most sqrt(H) log n. At typical starts the physical position x is comparable to n log n; all relevant wheel quantities are n^o(1). Assume first that the central window and a bounded number of neighboring wheel periods stay in one sieve block. The endpoint law outside it is exp(−Ω(log² n)) by Bernoulli count tails.

Let Q be the block modulus, d=φ(Q), q the retention scale on that window, and A=Q/x. In any fixed wheel column use integer period index t. If F_t(z) is the count generating product of all fresh survivor-retentions before that column position, then
```
 F_(t+1)(z)=F_t(z) U_t(z),   U_t(z)=∏_(one intervening wheel) (1+q_h(t)(z−1)).
```
The t-dependent rates are Q/[d log(x_h+tQ)] in this block, so their jth real derivatives are O_j(q A^j) after choosing a local coordinate origin. Fix any positive integer m. On |θ|≤H^(−2/5) put z=exp(iθ), B=d q |θ|+A. Here d q |θ|=o(1). Product differentiation with at most j factors differentiated gives
```
 |Δ^j(U_t−1)| = O_j(dq |θ| A^j),    j=0,…,m.
```
For j=0 use telescoping across the factors of modulus ≤1. For j≥1 each differentiated factor contributes q|θ| times its appropriate A power, and summing the one or more differentiated positions changes only the fixed constant because d q |θ|=o(1). Convert derivatives to finite differences by integrating over unit intervals.

Write Δ^l F_t=F_t V_l(t). Then V_0=1 and V_(l+1)=ΔV_l+(U_t−1)V_l(t+1). The discrete product rule gives by induction |Δ^j V_l|≤C_(l,j) B^l A^j for l+j≤m, since A≤B. Also |F_t(exp(iθ))|≤exp(−c_0 H θ²) on the central window: its pre-candidate count variance is comparable to H. Multiplying by the smooth single-site rate q_t and using the discrete product rule once more bounds the mth weight difference on the low-frequency arc by C_m q B^m exp(−c_0 H θ²). Off that arc each term separately is exp(−Ω(H^(1/5))) by the Bernoulli characteristic-product bound. Extracting the coefficient at count H−1 by Fourier inversion therefore yields
```
  |Δ^m w_t| ≤ C_m q H^(-1/2) (dq H^(-1/2)+A)^m
                       + superpolynomially small error .
```
Keep these weights only in the central window. The O(m) boundary terms per column are negligible by the same endpoint tail estimate applied in its neighboring wheel periods (changing expected rank by O(m d q)=n^o(1)). Across all columns there are O(sqrt(H) log n / q + d) central positions, since the expected rank increment per period is comparable to d q. Thus summed over t and columns, the mth difference variation is O_m(log n (dq/sqrt(H)+Q/x)^m) plus a superpolynomial error.

For M=2^(k−1) odd words at bit count k, a given column runs through all odd phases once in every M steps. Its nonzero Fourier modes modulo M are bounded by its mth variation times |1−exp(2π i j/M)|^(-m), by summation by parts. For m≥2 the sum of those factors is O_m(M^m). Summing column errors shows that the joint law differs in TV from its true wheel-column marginal times uniform odd words by
```
     O_m(log n · [M(dq/√H + Q/x)]^m)
             + superpolynomially small error .
```
The bracket is n^(c−γ/2+o(1)), so any prescribed polynomial decay follows by taking a sufficiently large fixed m. No freezing error has been charged.

## 2. Dense samples and the apex read

Choose an exponent η with max(γ,1/2)<η<1. Delete ranks within n^η of the deterministic expected ranks at sieve boundaries in the relevant range. There are O(log n) possible boundaries, and this deletes O(log n·(n^η/P+1)) of n/P grid sites, P the grid spacing. The exposed start's expected rank differs from its selected rank by less than n^η/4 except with superpolynomially small probability, uniformly over these deterministic sites, by the count concentration at deterministic rank boundaries. The fresh central range is then interior: it ends around the expected rank of the exposed start plus H, with spread O(√H log n), and both its boundaries and the extra m cycles lie away from the sieve jumps. An early prefix product may have crossed a wheel boundary *before* the central range; the Fourier proof only requires the **increments indexed by t** to lie in the fixed block, and the earlier factors merely add to the independent past variance.

With m large enough, sum the conditional TV errors over the O(n^(1−δ)) samples in a band and then over dyadic bands. Conditional maximal coupling gives independent uniform comparison words and finitely many unequal bands almost surely. Finally a proper Lucas submask of a multiple of the dyadic spacing P is at most r−P, so everything except the endpoint in the parity read has been exposed before the final H successes. The mask therefore makes re-encoding the low mod-four bit an invertible operation with the exposed past held fixed. The model's eventual height cap identifies that parity with the actual model apex. No analogous cap or mixing claim is justified for actual primes.
