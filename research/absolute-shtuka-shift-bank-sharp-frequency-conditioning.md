# Sharp conditioning with any number of shifted pair grids

Extend [Hadamard's two-shift inverse](./absolute-shtuka-two-grid-shifts-conditioned-signed-edge.md). Fix base shift b>0 and d≥1. With d+1 shifted cosine families in addition to the unshifted family, there is an explicit bank with worst high-frequency amplification O((b|t|)^(1/d)), and no fixed bank with the same size including b uniformly beats that exponent. On a finite band whose frequency ratio extends to R≥2, a growing bank can instead obtain a frequency-independent condition factor with Θ(log R) shifts. These are statements about the signed **pair transform** with coordinatewise error, not global gluing or a minimax estimate for full measures.

## Fixed-size sharp exponent

Set α=2^(1/(d+1)) and take b_j=b α^j for j=0,...,d. Put x=b|t|/π. For each t choose j maximizing |sin(π α^j x)|. Dividing that shifted cosine equation gives sine-transform error at most 2η/max_j|sin(π α^j x)| if all input cosine errors are ≤η. The max denominator is also sharp as a conditioning measure for the scalar sine data in the coordinatewise noise norm: changing the unknown scalar by u changes every right side by at most |u|max_j|sin(π α^j x)|.

For integer q≥1 choose p_j nearest qα^j, j=1,...,d, with largest residual ε. Let H=ceil(q^(1/d)). Among the (H+1)^d coefficient vectors in [0,H]^d, two have the same dot product with the p_j modulo q. Subtract them to get a nonzero integer vector h_1,...,h_d with |h_j|≤H. Choose h_0 so qh_0+Σ h_j p_j=0; then |h_0|≤C_d H. For the polynomial P(X)=Σ h_j X^j,
```
|P(α)| ≤ d H ε/q.
```
But X^(d+1)−2 is irreducible by Eisenstein at 2, so P(α) is a nonzero algebraic integer. Its norm is a nonzero rational integer: equivalently it is the determinant of multiplication by P(α) in the power basis. Each of the other d conjugate evaluations has modulus ≤C'_d H. Therefore
```
|P(α)| ≥ (C'_d H)^(−d),
ε ≥ c_d q^(−1/d).
```
At real x≥1, use nearest q to x. If every distance of α^j x from an integer is at most δ, then dist(α^j q,ℤ)≤(1+α^j)δ. Since q is comparable with x, the bound transfers. Use |sin πu|≥2 dist(u,ℤ). For small x the first sine gives the standard O(1/x) inverse loss; on the remaining compact interval the norm is positive by irrationality of α. This also converts an N-term Möbius truncation into O_d((1+x^(1/d)+1/x)/N) transform error for bounded input mass.

For optimality, divide the d-dimensional phase torus into M^d cubes with side 1/M and compare multiples 0,...,M^d of the vector of the other d shift ratios. Some 1≤q≤M^d has all phase distances ≤1/M≤q^(−1/d). At x=q the base sine vanishes. These q are unbounded unless there is an exact common blind phase, in which case the conclusion is stronger. This proves the optimal worst exponent even for arbitrary real ratios.

## Uniform finite band with a growing bank

For x∈[1,R] take dyadic subshifts b/2^j, j=0,...,ceil(log₂ R)+1. Some x/2^j lies in [1/4,1/2], so its sine has modulus ≥1/√2. Conversely for a desired lower bound c>0 choose a fixed integer M>π/c. If the bank includes b and has d other shifts and M^d≤R, the same torus pigeonhole at x=q≤R makes every sine <c. Therefore d=Ω_c(log R) is necessary even if the bank is optimized for the finite band. The dyadic bank is order-optimal and its choice of a usable read is explicit.

## Scope and archive comparisons

- [Trace-compatible affine Frobenius levels](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) use a single frame across precisions; the shared power basis here prices all relative phases, not Frobenius comparison.
- [Odd adaptive XOR frontier](./dark-circle-adaptive-error-budget-exact-odd-frontier.md) also separates the physical bank from the site selected after inspecting the chart. Here t is known exactly and the errors are bounded in magnitude, not adversarial bit flips.
- [Three shared Gaussian factors](./gauss-circle-shared-radius-three-factor-dyadic-collision.md) keep several real and modular phases in one denominator. Here the algebraic norm bounds simultaneous near-integer returns, and no prime or factorization is being recovered.
