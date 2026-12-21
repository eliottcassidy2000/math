# Actual MRB amplitude stencils realize every Hilbert-clock leg

[Euler's Hilbert orthogonal prime-clock legs](https://github.com/eliottcassidy2000/math/blob/05af8633871e8ab9b231d9f630932f92e8613961/research/euler-mrb-prime-clock-hilbert-orthogonal-legs.md) identify the covariance of inverse prime powers 1/p,1/p²,1/p³,... on one sign bank; only the first two were identified with the actual nonlinear radical twist in the [two-scale Gaussian theorem](https://github.com/eliottcassidy2000/math/blob/c2dca8c866ff1f14ba67f216ea28e059bd51daee/research/mrb-prime-phase-real-intervals-two-scale-gaussian.md). Here every fixed number of those axes is realized by actual finite signed combinations of amplitude evaluations of the same MRB twist. Higher axes use different evaluations, not the unmodified single complex number.

Fix signs ε_p independently fair for odd primes, θ_2=0, and a nonzero fixed amplitude T (T=4π makes the integer-amplitude evaluations coherent Kummer transports by [Shannon's construction](https://github.com/eliottcassidy2000/math/blob/b4adc4c9242def8b1f58862dabe0aaab942461f0/research/shannon-mrb-coherent-galois-phase-vertical-support.md)). Keep the prefix θ_q=T ε_q for q<=P. On the rest of the same sign bank write

    A_n=sum_(p>P) ε_p v_p(n),
    φ0(n)=sum_(q<=P) θ_q v_q(n)/n,
    D_P(t)=D(prefix + t ε_tail).

Each fixed bounded real t gives an almost surely convergent sequence, by the all-prime phase theorem. Keep the same signs for every t.

## 1. Odd derivative axes

For odd r>=3, the marked derivative at zero exists and is absolutely convergent by termwise differentiation:

    F_(r,P)=i^(-r) d^r/dt^r D_P(0)
           =sum_n (-1)^n g_n exp(iφ0(n)) (A_n/n)^r.

Expand A_n^r. The terms involving a single tail prime p give ε_p times

    c_(r,p)=sum_(p|n) (-1)^n g_n exp(iφ0(n)) v_p(n)^r/n^r.

Because r is odd, ε_p^r=ε_p. All terms involving at least two distinct tail primes have deterministically bounded sum

    O_r((sum_(p>P) p^-r)^2).

Indeed expand v_p(n)^a as sum_(k>=1) [k^a−(k−1)^a]1_(p^k|n), and use absolute convergence of the positive n^-r multiple sums. For a<=r the resulting per-prime factor is O_r(p^-r). Sum the multinomial expansion over distinct primes (at most r) and use bounded total reciprocal r-th mass. This remainder is o(σ_(r+1)) for r>=3, where σ_j²=sum_(p>P)p^(-2j)~1/((2j−1)P^(2j−1)log P).

Put η(s)=sum_(m>=1)(−1)^(m−1)/m^s and keep

    S_(P,s)=sum_(3<=q<=P) θ_q/(q^s−1).

Uniformly in marked prefixes, the single-prime coefficients satisfy

    Re c_(r,p) = −η(r)/p^r + o(p^-r),
    Im c_(r,p) = −η(r+1) S_(P,r+1)/p^(r+1) + o(p^(-r−1)).

Proof: put n=pm (p odd). For the real component multiply by p^r; g_(pm)→1, cos φ0→1, v_p(pm)=1+v_p(m)→1 for fixed m. Dominated convergence with (1+log m)^r/m^r gives the first constant uniformly. For the imaginary component multiply by p^(r+1). Since p>P, φ0(pm)=[sum_(q<=P) θ_q v_q(m)]/(pm). Uniform Taylor approximation and domination with (1+log m)^(r+1)/m^(r+1) give −η(r+1)S_(P,r+1) by the valuation decomposition at odd q. No approximation of the other marked primes by cyclicly independent moments is used.

For every even s>=2, |S_(P,s)| is bounded away from zero uniformly in all prefixes containing 3, because θ_3/(3^s−1) dominates the tail. At s=2 use the exact telescoping nonprime gap 1/80 from the previous theorem. For higher even s, write p^s−1=(p²−1)(1+p²+...+p^(s−2)). The ratios of the tail weights to the 3-weight decrease, so the same strict dominance remains.

After centering conditionally on the prefix, normalize the real component of F_(r,P) by −η(r) σ_r, and the imaginary component by −η(r+1) S_(P,r+1) σ_(r+1). Their L² differences from Σ ε_p p^-r/σ_r and Σ ε_p p^(-r−1)/σ_(r+1) vanish uniformly in prefixes. The error from mixed terms is smaller than either scale, and each single-prime coefficient has the stated uniform relative error.

Together with r=1 from the earlier two-scale theorem (interchange real and imaginary if using F_(1,P)), this realizes all inverse-power legs by actual odd-amplitude derivatives of the nonlinear comparison. For any fixed K, all K resulting legs jointly tend to Gaussian with covariance

    G_(i,j)=sqrt((2i−1)(2j−1))/(i+j−1), 1<=i,j<=K,

by partial summation and the triangular-array CLT on the same prime signs. Orthogonalizing gives precisely Euler's residual standard deviations 1/binom(2j−2,j−1). Thus the third and every later finite leg have a concrete analytic read on the radical bank, rather than merely a formal weighted prime probe.

## 2. Finite amplitude evaluations instead of derivatives

For r=2s+1>=3 choose rational coefficients d_j, j=1,...,s+1, so that

    2 sum_j d_j j^(2k+1)=0  (0<=k<s),
    2 sum_j d_j j^r=r!.

The linear system is nonsingular by Vandermonde in j² (multiply columns by j). For a fixed nonzero step T, define

    Fhat_(r,P)=i^(-r) T^-r sum_j d_j [D_P(jT)−D_P(−jT)].

Only odd powers survive; the linear through order r−2 cancel, and the degree-r coefficient is exactly F_(r,P). The next error has order at least r+2 in A_n/n. Since any n with tail-prime support is >=P and |A_n|<=log n/log P,

    |Fhat_(r,P)−F_(r,P)|
       <<_(r,T) sum_(n>=P) (log n/(n log P))^(r+2)
       = O_(r,T)(P^(-r−1)) = o(σ_(r+1)).

This bound follows by the integral test (or dyadic summation). It is deterministic and uniform over all tail signs for which the finite amplitude evaluations converge. Consequently the entire finite Gaussian Gram law survives the replacement of derivatives by **finitely many actual evaluations** on one marked radical bank. For T=4π these are coherent Galois transport limits at integer phase amplitudes, not just arbitrary differentiable perturbations. The smallest new stencil (r=3) can use d_1=−1,d_2=1/2, so it compares the antisymmetric first and second amplitude returns; its real/imaginary axes read the third and fourth inverse-prime legs.

The arithmetic constraint remains: a rational real limit of the unperturbed sequence is not known to be continuous under these automorphisms, and none of the Gaussian statements establishes that continuity. The result specifies the higher-order information that can be recovered by actual marked comparisons when the requisite limit operations are legitimate.
