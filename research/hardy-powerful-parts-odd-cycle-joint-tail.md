# Powerful-part odd cycles: exact simultaneous tail and independent edge overshoots

Take m>=3 distinct fixed integer offsets indexed cyclically, with m odd. Let X_i=B₂(n+a_i) be the full sitewise powerful part. In natural density, as T tends to infinity,

    dens{X_i X_(i+1) >= T for all i}
      ~ 2^(m−1) H(1/2,...,1/2) T^(−m/4),

where H is the absolutely convergent joint square-removal Euler factor for the m sites. Thus the triangle costs exponent 3/4 and the pentagon costs 5/4. There is no logarithmic factor. Conditional on all the inequalities, the m quantities log(X_i X_(i+1)/T) jointly converge to **independent exponentials of rate 1/4**. This extends the [overlapping-window tail](https://github.com/eliottcassidy2000/math/blob/dc3daf0acda6479ee4d8f9d33660e29592c17afe/research/littlewood-erdos367-935-overlapping-powerful-window-joint-tail.md) to a cycle of overlapping edge tests.

## Local model and square carrier

The fixed-offset joint law in natural density is the independent-prime Haar law, by finite CRT and the p² truncation bound. At each prime remove one square carrier per vertex, multiplying the local moment by ∏_i(1−p^(−2+2z_i)). For primes above the offset diameter at most one coordinate has a nontrivial exponent. Cancellation of its exponent-two term and absolute convergence of the exponent-three and mixed remainders give a global signed correction h(u_1,...,u_m) with Σ|h(u)|∏u_i^σ<∞ for any fixed 1/2<σ<2/3, precisely as in the [fixed-window tail](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md). For the finitely many small primes at most one valuation can grow beyond the maximum overlap. Evaluated at z_i=1/2 the signed sum is H, a strictly positive product of positive factors with summable deviations from 1.

For a fixed h-register u, the remaining variables have weights ∏b_i^−2 at X_i=u_i b_i², b_i positive integers. Set x_i=b_i √u_i/T^(1/4). Then the edge conditions are x_i x_(i+1)>=1. On any compact box in the positive orthant the rescaled discrete sum converges by the rectangular-mesh Riemann theorem, with factor T^(−m/4)∏√u_i and density ∏x_i^−2.

The Riemann limit is global: in each b-coordinate use the upper mesh box from b_i to b_i+1. The edge conditions are monotone, and b_i^−2 <= 2∫_[b_i,b_i+1] v^−2 dv. Thus the rescaled total is uniformly bounded by 2^m times the limiting integral; tails off a compact box also vanish as the box exhausts the orthant (for each fixed u the lattice mesh tends to zero). The same compact argument applies to extra lower cuts x_i x_(i+1)>=exp(s_i/2) for fixed nonnegative s_i. Hence the bound by a constant times ∏√u_i allows the signed correction to be summed by dominated convergence.

## Odd-cycle determinant

Set y_i=log x_i and w_i=y_i+y_(i+1). The domain is w_i>=0. The cyclic determinant is |det(I+S)|=2 for odd m, and Σ y_i=(1/2)Σ w_i. Since x_i^−2 dx_i=exp(−y_i)dy_i, the integral is

    (1/2) ∫_(w_i>=0) exp[−(1/2)Σ w_i] dw
      = 2^(m−1).

If log(X_i X_(i+1)/T)>=s_i, impose w_i>=s_i/2; the same computation multiplies the constant by exp[−Σ s_i/4]. Taking the ratio gives the joint independent exponential overshoot law. The change of variables is invertible only for odd cycles: an even cycle has an alternating null direction, so this formula is not an even-cycle tail law.

All limits take natural density first. No claim is made about maxima of individual windows or a solution of Erdős #367 or #935.
