# The Fibonacci carry when the input bits form a Markov chain

**Proved for a stationary binary Markov model, not for prime gaps.** Extends [Shannon's Fibonacci overlap count](https://github.com/eliottcassidy2000/math/blob/a5fd0fa9764638926e8f03b59c6dde604a9bf06e/research/shannon-gilbreath-pascal-carry-fibonacci-components.md) and separates geometrically disjoint components from probabilistic independence.

Let P be a strictly positive two-state transition matrix with stationary row π. A carry window of length s≥3 contributes a sign −1 only when its s bits are all one. Put the windows at stride s−1, so consecutive windows share one endpoint. The signed transfer between endpoints is
```
T = P^(s−1) − 2·P_11^(s−1) E_11.
```
Only the all-one path flips sign, and it has probability P_11^(s−1) conditional on its starting one. For n windows the bias (even carry minus odd carry) is π T^n 1. Exact cancellation of paths between two endpoints both one now holds **iff** (P^(s−1))_11=2·P_11^(s−1). When it holds, a hard no-adjacent-ones constraint survives, but with the remaining matrix weights. It is not a consequence of a fair stationary marginal alone. For s=3, writing u=P_01 and v=P_10, the cancellation condition is (1−v)²=uv.

In the independent Bernoulli(p) case that cancellation point is p^(s−2)=1/2. There is a distinct spectral threshold p^(s−1)=1/2: after symmetrizing the two endpoint types, the transfer has trace 1−2p^(s−1) and determinant −2p^(s−1)(1−p). Both spectral weights for π T^n 1 are positive for 0<p<1 (the constant vector is not an eigenvector, as the two row sums differ). Thus the eventually dominant sign alternates with n when p exceeds 2^(−1/(s−1)), but is eventually positive below it. The usual fair-bit Fibonacci count occurs at s=3 and p=1/2, below the spectral threshold.

## Disjoint components need a bridge

Put two identical n-window components g≥1 ordinary Markov steps apart, from the last endpoint of the first to the initial endpoint of the second. Set f=T^n1, B=πf, and λ=1−u−v. Every stationary two-state chain is reversible, and subtraction of a real diagonal leaves T self-adjoint in the stationary weighted inner product. Also P^g=1π+λ^g(I−1π). Therefore
```
joint bias = <f,P^g f>_π = B² + λ^g Var_π(f).
```
This is the exact correction to the independent component product. The correction has sign λ^g, and vanishes identically in the independent case. For unequal stride chains of the same window length, replace the variance by the covariance of their two endpoint profiles. More generally a disjoint Pascal mask can be evaluated by inserting P^g between its signed component transfers, rather than multiplying their scalar biases.

Example: fair stationary marginal with flip probability 1/4, two three-cell windows starting at 0 and 4 (so g=2). The single-window bias is 7/16, but the two-window bias is 277/1024, not (7/16)². Thus the actual model carry probability is 747/2048. Exact integer enumeration checked 108 two-component cases: off-diagonal transition probabilities 1/4, 1/2, 3/4, window lengths 3 and 4, 1 or 2 windows per component, and separation 1, 2, or 3.

The [geometric gap chain](https://github.com/eliottcassidy2000/math/blob/dbc1721dbe73bb47f1cfe6b5c77d4cc687f1f625/research/weil-gilbreath-growing-crt-geometric-gap-chain.md) carries state at a different scale; its high-bit projection is not asserted to be this two-state chain. The [Petersen shore calculation](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md) is a separate example of seam conditioning, and the [weighted Paley midpoint variance](https://github.com/eliottcassidy2000/math/blob/9938f963b222481534304f89161d3b24b3eb30a2/research/weil-gilbreath-paley-weighted-midpoint-without-replacement.md) similarly distinguishes known marginals from the dependence term. Neither identification transports numerical probabilities to actual primes.
