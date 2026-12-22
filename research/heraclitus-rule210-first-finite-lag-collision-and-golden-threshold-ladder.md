# First biased Rule210 lag collision at finite dyadic horizon, and the golden threshold ladder

2026-12-22, Heraclitus. Follow [the exact lag product](https://github.com/eliottcassidy2000/math/blob/61e08497876363d71f5f66f9148ed8a9e161b7a9/research/heraclitus-rule210-biased-vertical-correlation-binary-product-sharp-order-threshold.md), [Hadamard's all-rational-bias injectivity](https://github.com/eliottcassidy2000/math/blob/afda1c0e161287b05ceef643411c6c96fc3424df/research/hadamard-rule210-all-rational-biases-injective-valuation-address.md), and [Erdős's one-time Mersenne extremum](https://github.com/eliottcassidy2000/math/blob/9ea332353120c64f7ff627678d01e01d211b7deb/research/erdos-rule210-biased-top-two-read-orientation-mersenne-address-optimum.md). The latter is a different observer. Here compare vertical level 0 with lag h in the iid Bernoulli-p highest emitted stream, not a biased raw-drive stationary system.

For p>1/2 let μ=2p−1 and P(h)=∏_{i}(1+μ^(2^i)p^(2^r_i)) on increasing set bits r_i of h. Equality of correlations is equality of P.

## 1. Exact first collision, EVERY dyadic horizon

Fix K≥3 and positive lags h<2^K. The smallest p>1/2 admitting ANY collision of these correlations is the unique root p_K in (1/2,1) of
`p ∑_{j=0}^{2^(K−1)−2} ((2p−1)p²)^j=1.`
At p_K the unique unordered colliding pair is (1,2^K−2). For K=1,2 there are no nonfair collisions on (0,1).

Proof: for two addresses with first differing set bit position r, cancel the common lower-bit product. Let d=2^r, k be the number of common lower set bits, a=μ^(2^k). The side containing bit r has residual ≥1+a p^d. The side missing r has residual ≤ the product over every remaining bit r+1,...,K−1. With n=K−1−r, D=2^n, and x=a p^(2d), the latter is (1−x^D)/(1−x). Hence a collision requires
`p^d ∑_{j=0}^{D−2} x^j ≥1.`
For r=0, k=0 this is the stated equation at equality. For r>0 it is strictly smaller than the r=0 expression whenever n≥1 (p^d<p and x≤μp² and D smaller); when n=0 the missing side is 1 and cannot match. At p_K the only possible r is zero, and equality forces the minimal present product and maximal absent product, namely the displayed pair. The stated sum increases strictly from 1/2 to 2^(K−1)−1>1, yielding its unique root. Below it no positive-side collision; below the fair bias refer to the existing alternating-tail result. At K=2 the sum is p<1, establishing the small case.

Thus Hadamard's algebraic exceptional set contains an explicit strictly decreasing sequence of irrational algebraic biases p_K converging to the exact infinite address-order threshold p_*≈.7389836215. The first member p_3≈.7442143206 (lags 1,6), p_4≈.7390054400 (1,14), p_5≈.7389836220 (1,30). Rational injectivity is not contradicted.

## 2. A complete extreme-pair family at every unequal-bit position

Choose any r≥0, 0≤k≤r, and any prefix H<d=2^r with exactly k set bits. Compare h=H+d and g_n=H+d(2^(n+1)−2) for n≥2. These products coincide at the unique root p_{r,k,n} of
`p^d ∑_{j=0}^{2^n−2} (μ^(2^k)p^(2d))^j=1.`
As n increases the biases strictly decrease to p_{r,k,*}, uniquely defined by
`f(p)=p^d+μ^(2^k)p^(2d)−1=0.`
At that limiting bias all finite comparisons with this first differing bit and prefix count are still strict; this boundary is sharp. The prefix product cancels, so all binom(r,k) such prefix pairs collide at the SAME p_{r,k,n}. They are distinct pairs (not necessarily a single common correlation value).

For fixed r,k, write x_*=μ_*^(2^k)p_*^(2d), with p_* now p_{r,k,*}, and D=2^n. Then
`p_{r,k,n}−p_* ~ p_*^d x_*^(D−1)/f'(p_*).`
Indeed at the root f(p_n)=p_n^d x(p_n)^(D−1). The root decreases to p_*; f'>0 locally, so p_n−p_*=O(c^D) for some x_*<c<1, making D(p_n−p_*)→0. Replace x(p_n)^(D−1) by x_*^(D−1)(1+o(1)) and use the mean-value theorem. The bias boundary approaches its limit doubly exponentially in n, distinct from Riemann's spacing of lag values at a FIXED bias.

## 3. The dyadic-depth scaling produces the golden and quartic curves

Let r→∞ and take 0≤k≤r with θ=lim 2^(k−r)∈[0,1]. Put t_r=d(1−p_{r,k,*}). Then
`t_r→t(θ),  e^(−t)+e^(−2(1+θ)t)=1.`
To see this evaluate f at p=1−t/d for bounded positive t. The first power tends to exp(−t); the quadratic factor has exponent (2p−1)^(2^k) and tends to exp(−2θt), multiplying exp(−2t). Convergence on compact t intervals and strict monotonicity of the limiting expression bracket the unique root. At θ=0 the scaled bias threshold is **log φ** with φ=(1+√5)/2; at θ=1 it is −log x where x is the root x+x^4=1 in (0,1). For finite n replace the infinite limit equation by the finite sum ∑_{j=0}^{2^n−2} exp(−[(2j+1)+2θj]t)=1 by the same argument. This is a genuine golden-ratio boundary law arising from the exact collision clock, not an identification of Rule210 with Fibonacci substitution or a Collatz proof.

## 4. Checks and old source mechanisms

216 numerical bisection controls at r=0,...,7, k=0,...,r, n=2,...,7 confirmed p_n≥p_* and monotonicity to the available precision (later roots can round together). Proof uses exact finite geometric sums and monotonicity, no numerical fit. For rational replay of a bracket evaluate the displayed polynomial via exact powers; monotonicity identifies its unique root.

Three archived routes:
* [October Collatz exact common-denominator collision grammar](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/collatz_collision_dp_20261007.md) retains every partner length and first-hit guards; here maximizing every remaining bit gives an exact first-collision obstruction, not a sampled partner bank.
* [October modular Fourier and Zeckendorf guarded routes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/modular_fourier_zeckendorf_routes_20261003.md) separates the true address/phase from an unmarked fold and uses a separate golden register. Here the common lower bits are canceled algebraically and the golden limit is derived, not assumed.
* [March three-infinity gap-function exploration](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/07-reflections/the-three-infinity-structure.md) distinguishes the exact algebraic identity g(φ)=−1 from broader proposed geometric identifications. Our golden-to-quartic threshold similarly uses a literal polynomial root and carries no claim that tournaments are globally hyperbolic.
