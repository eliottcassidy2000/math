# Positive block pools: exact parity criterion and sharp small-noise inverse

The [two-forward-block pooled four-prime test](https://github.com/eliottcassidy2000/math/blob/ffce4f98478f747f32c2f1af69cf58be74c57e10/research/hardy-littlewood-twin-deficit-two-forward-block-pooling.md) uses lags 1 and 2. Here is the complete criterion for any fixed finite nonempty set S of positive integer lags, with limiting weights a_s>0 summing to 1. Write
```
e_j = x_j sum_(s∈S) a_(j,s) x_(j+s) − 1,
P(z) = sum_(s∈S) a_s z^s,    g = gcd(S),
```
with positive weights a_(j,s) summing to 1 and tending to a_s, and 0≤x_j≤K. Then vanishing e_j forces x_j→1 **if and only if at least one s/g is even**. In the detectable case let h_k be the Taylor coefficients of 1/(1+P(z)) about zero. They are exponentially summable, and if ε=limsup|e_j| is small then
```
limsup |x_j−1| ≤ (sum_(k≥0) |h_k|) ε + O_(S,a,K)(ε²).
```
The coefficient of ε is sharp in bounded positive models (with any fixed bound K>1), even if restricted to periodic intensities and the same asymptotic weights. So the reduction identifies not just which pooled tests have a blind alternating signal but also their exact first-order worst-case amplification.

For prime counts take x_j to be block mass divided by its predicted mass and pool across the listed later blocks, with any fixed positive multipliers on the pooled counts. The limiting weights are proportional to those multipliers times 2^s. Bounding normalized prime counts uses the same upper sieve as the linked paper. On each rescaled dyadic grid the positive-parity criterion gives the endpoint asymptotic; a dense set of such grids recovers the twin asymptotic and the triangle-deficit bound. The weighted four-prime estimates for those pools are not proved here.

## First establish nonlinear control

For ε small an upper bound K and |e_j|≤ε+o(1) bound the late x_j away from zero. Put m=liminf x_j and M=limsup x_j. The two extreme subsequences give 1−ε≤mM≤1+ε. On a subsequence tending to M, the forward weighted mean is at most (1+ε)/M=m+O(ε). All its terms are at least m−o(1), so every next coordinate at a lag in S lies at m+O(ε)+o(1). Similarly when the current coordinate is m+O(ε)+o(1), all next coordinates lie at M+O(ε)+o(1). The same statements hold starting within O(ε) of an extremum, by division on the compact positive range; constants may grow with the number of steps but never with the index.

If some s/g is even, some other t/g is odd. Set b=gcd(s,t). The common address st/b is reached by t/b copies of lag s (odd many) or s/b copies of lag t (even many). Following both paths from the same M-subsequence forces the same coordinate to be m+O(ε)+o(1) and M+O(ε)+o(1). Hence M−m=O(ε), and the product bound gives m,M=1+O(ε). If all s/g are odd, assign alternating reciprocal intensities r and 1/r along each residue class modulo g. All errors are then exactly zero for any choices of the weights. Such a pattern can also be realized by synthetic integer counts on dyadic blocks by rounding each block target; the relative rounding tends to zero.

## The exact linear coefficient

On |z|<1, |P(z)|<1. On |z|=1, a zero of 1+P can occur only if z^s=−1 for every s∈S, since equality is required in the triangle inequality for the positive weights. The same two paths to st/b forbid this when normalized lags have mixed parity. Conversely z=exp(iπ/g) works when they are all odd. In the detectable case the nearest root has absolute value >1, giving exponential decay of the h_k.

Let U be the forward shift on bounded sequences modulo sequences tending to zero. This quotient has sup norm equal to limsup absolute value, and ||U||≤1. Set u=x−1. Since varying weights tend to the constants, the exact relation in the quotient is
```
e=(I+P(U))u+u·P(U)u.
```
The Taylor series supplies the bounded inverse; the quadratic term is O(ε²) by the already proved nonlinear estimate. This yields the stated coefficient.

For sharpness take an arbitrary large integer L. Choose a bounded periodic sequence b_j, of period larger than L, with b_0,…,b_L equal to the signs of h_0,…,h_L (use any sign at a zero). Put v=∑h_k U^k b and x=1+λv for small λ>0. Then (I+P(U))v=b, its limsup norm is at least ∑_(k≤L)|h_k|−∑_(k>L)|h_k|, and limsup|e_j|=λ+O(λ²). Let λ→0 then L→∞. Periodic block intensities can again be converted to integer counts by rounding the block totals at large scales. Thus the sharp amplification is the ℓ¹ impulse response, not merely the inverse at a single Fourier mode.

## Structural link

The two trajectories ending at the same address act like the [cycle-gain taper test](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md): one retained path reverses the extremum and the other preserves it. Here this is a parity relation in a commuting semigroup of delays, rather than equality of gains on the edges of a graph. The positivity of the pool is what allows an exact nonlinear extremum argument before using the linear inverse.
