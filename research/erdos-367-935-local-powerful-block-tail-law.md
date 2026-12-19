# Local distribution and sharp tail of powerful blocks, without abc

This extends the [exact transfer between Erdős #367 and #935](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md). Fix k≥1. For n uniform in [X,2X]∩Z, set P_k(n)=∏_(0≤i<k) B₂(n+i) and Q_k(n)=B₂(∏_(0≤i<k)(n+i)). Both have an unconditional limiting local law. For either variable T, let T_∞ be its limit. Then
```
Pr(T_∞>Y) ~ C_(k,T) (log Y)^(k−1)/sqrt(Y)   as Y→∞,
C_(k,T) = [1/(2^(k−1)(k−1)!)] ∏_p (1−1/p)^k E[p^(L_(p,T)/2)] > 0.
```
Here L_(p,P) and L_(p,Q) are the local exponents below, evaluated at one Haar-uniform p-adic address for the whole block. The same asymptotic holds for uniform starts in [X,2X] if Y→∞ and Y≤(log X)^(2−ε) for fixed ε>0. This is a local distribution, not a pointwise bound for the original problems.

## Independent prime addresses, not independent block sites

Take independent x_p∈Z_p with Haar probability. Set a_i=v_p(x_p+i) at the k sites, ignoring the probability-zero event of a literal zero. Then
```
L_(p,P)=Σ_i a_i 1_(a_i≥2),
L_(p,Q)=(Σ_i a_i) 1_(Σ_i a_i≥2).
```
The Euler product T_∞=∏p^(L_(p,T)) is almost surely finite: for p≥k, at most one site is divisible by p, and the probability of any nontrivial contribution is k/p². Only primes p<k can have different local laws for P and Q. Thus their tail-constant ratio is a finite product of local expectations, not an assertion that the site-wise tails are independent.

For an explicit approximation rate let z=c_k log X for a sufficiently small fixed c_k, and for p≤z take e_p=ceil(2 log z/log p). The truncated laws read residues modulo p^e_p and cap valuations at e_p. The combined modulus M has log M=O(z), by the elementary Chebyshev number-of-primes bound, so choose c_k to give M≤sqrt(X). The residue law of uniform starts differs from full CRT by total variation O(M/X). A cap is hit with probability O_k(Σ_(p≤z) p^(−e_p)+z/X)=O_k(1/z) in either model. For p>z≥k a change needs a multiple of p² in the block. For a finite interval only p≤sqrt(3X) matter, giving probability O_k(Σ_(p>z) p^(−2)+X^(−1/2))=O_k(1/z); the infinite model uses the same sum without the last error. This gives a joint total variation approximation O_k(1/log X), even for the pair (P_k,Q_k).

## Isolate the square pole and retain the exact coefficient

Write w_l=Pr(T_∞=l). For Re(s)<1/2 the generating series is
```
Σ_l w_l l^s = ζ(2−2s)^k H(s),
H(s)=∏_p (1−p^(2s−2))^k E[p^(s L_(p,T))].
```
For p≥k the local expectation is exactly
```
1 − k/p² + k(1−1/p) Σ_(a≥2) p^(a(s−1)).
```
At every real σ<2/3, the factors of H=Σ_d c_d d^s are absolutely convergent in coefficient norm: the leading degree-two term cancels, its residual is O_k(p^(2σ−3)), and the degree-three and higher local contributions are O_k(p^(3σ−3)); products of degree-two terms contribute O_k(p^(4σ−4)). Include also the constant error O_k(p^−2). The finite small-prime factors are absolutely convergent for σ<1 because all but at most one of the k valuations are uniformly bounded for each fixed p. Hence Σ_d |c_d| d^(1/2+η)<∞ for fixed 0<η<1/6. At 1/2 each factor is positive and the convergent product is nonzero.

Let τ_k(a) count ordered factorizations of a into k positive integers. Comparing coefficients gives w_l=Σ_(d a²=l) c_d τ_k(a)/a². The elementary divisor summatory asymptotic and partial summation give
```
Σ_(a>Z) τ_k(a)/a² ~ (log Z)^(k−1)/((k−1)! Z),
```
with uniform upper bound O_k((1+log Z)^(k−1)/Z) for Z≥1. Insert Z=sqrt(Y/d) in the convolution. For fixed d the normalized term tends to c_d sqrt(d)/(2^(k−1)(k−1)!). For d≤Y the bound gives domination by a constant times |c_d|sqrt(d); the d>Y terms are O(Y^(−1/2−η)). Dominated convergence proves the constant H(1/2)/(2^(k−1)(k−1)!). Finally the total variation error is negligible compared to this tail when Y≤(log X)^(2−ε). [Euler's CRT stopping bound](https://github.com/eliottcassidy2000/math/blob/ca3de57b28306451b13275a1eb9270a1fa5edc54/research/erdos-367-935-unconditional-exception-set-three-quarters.md) works at much larger thresholds but gives an upper bound rather than this asymptotic.

Archive transfers: [the integral seam](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) retains a repeated prime on one shared address; the [uniform target ladder](https://github.com/eliottcassidy2000/math/blob/7c6cc34a8de8dde291e260d0450f10659f11f1b0/research/markoff-dyadic-uniform-target-full-distribution-and-moments.md) separates the local law from rare extremizers; and the [Collatz first-hit ledger](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) motivates capping an address only after pricing the omitted valuation. Here the pole order k counts the marked slots, while repeated primes survive in the exact constant.
