# Erdős 367/935: exact tail in natural density for the powerful part of a fixed window

For k fixed, let W(n) = ∏_{j=0}^{k-1} B₂(n+j), where B₂ keeps the full power of each prime with exponent at least two. The natural density D_k(T) of W(n) >= T exists for every fixed T. As T tends to infinity,

    D_k(T) ~ C_k T^(-1/2) (log T)^(k-1),

where C_k is given below and is strictly positive. The same law, with a possibly different constant, holds for B₂(∏(n+j)), the whole-window version. This complements the sparse [Pell lower bounds](https://github.com/eliottcassidy2000/math/blob/77ef7b5ce5f1598c69f7bdcbb9af708650bfbec3/research/erdos367-935-square-root-log-loss-pell-lower-bound.md). It is not a bound at a growing threshold T=T(X) for the finite box n<=X, nor does it settle the pointwise conjecture.

## The independent-prime law

For each p draw an independent Haar-uniform x_p in Z_p. Let E_p be the exponent contributed by p to W from the k offsets x_p+j. Then the limiting random variable is W=∏p^{E_p}. To see this in natural density, first restrict to p<=R and truncate the valuations at a finite exponent, and use CRT; error from truncation tends to zero for fixed R. In n<=X the fraction of windows hit by any p² with p>R is at most k Σ_{p>R}p^{-2}+O_k(X^{-1/2}), since p<=sqrt(X+k). The independent model has the same tail bound without the finite-box error. For the whole-window version take R>=k so any p>R touches at most one offset.

For p>k, E_p takes value a>=2 with probability k(1-1/p)p^{-a}, and otherwise is zero. For the finitely many smaller primes the law can be different. But if one offset has valuation greater than max_{1<=d<k} v_p(d), all other valuations are bounded by that maximum. So their local exponential moments converge for real z<1.

## Extract the square carrier

Write F_p(z)=E[p^{zE_p}], and set H_p(z)=(1-p^{-2+2z})^k F_p(z). In the expansion H_p(z)=Σ_{a>=0}h(p^a)p^{az}, all coefficients are determined by this formula. For p>k the mass at exponent 0 is 1-k/p²; the exponent-2 term from F_p has weight k(1-1/p)p^{-2} and the product subtracts k p^{-2} times the mass at zero. For any fixed 1/2<z0<2/3 one therefore has
    |h(1;p)-1| + Σ_{a>=1}|h(p^a)| p^{a z0}
      = O_k(p^-2 + p^(-3+2z0) + p^(-3+3z0) + p^(-4+4z0)).
Here h(1;p) denotes the local constant term. The right side is summable over primes, and the small primes also converge absolutely. Hence the product defines a global signed coefficient sequence h(r), with Σ |h(r)| r^{z0}<∞. The distribution of W is its multiplicative convolution with the measure supported on squares m² of mass d_k(m)/m², obtained by expanding ζ(2-2z)^k.

The standard elementary divisor-sum main term Σ_{m<=u} d_k(m) ~ u (log u)^{k-1}/(k-1)! follows by induction on k from d_{k+1}=1*d_k and summation by parts (or directly by counting products of k positive integers). Partial summation gives Σ_{m²>=V} d_k(m)/m² ~ V^(-1/2) (log V)^{k-1}/[2^{k-1}(k-1)!]. Uniformly for V>=1 this tail is O_k(V^(-1/2)(1+log V)^{k-1}), and it is bounded for V<1. Substitute V=T/r into the convolution. After normalizing by T^(-1/2)(log T)^{k-1}, this uniform bound is O_k(sqrt r) for T>=2; dominated convergence applies. The result is
    C_k = [2^{k-1}(k-1)!]^-1 ∏_p (1-1/p)^k E[p^{E_p/2}].
Every factor is positive, and summable deviations from 1 give a nonzero product. For the whole-window statistic change only the finitely many local factors at p<=k, using the summed valuation before the test for exponent at least two.
