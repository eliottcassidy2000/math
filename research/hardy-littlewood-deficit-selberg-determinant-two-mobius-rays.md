# The twin-prime triangle bound reduces to a determinant-two Möbius sum with no prime weights

The [one-log divisor switch](https://github.com/eliottcassidy2000/math/blob/f6f7f84292ef943cc1d94c66daf221c865441dcf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md) evaluates the small divisors by Bombieri–Vinogradov and leaves one prime weight. The **second von Mangoldt** switch evaluates its small side by integer CRT alone and eliminates both prime weights from the remainder. The remaining observation is an ordered determinant-two relation, not a Fourier statistic on unmarked residues.

For X<n≤2X put P(n)=n(n+2), and restrict to odd n. Choose D=floor(X/(log X)^B), fixed B≥6. Define

    T(X) = Σ μ(a)μ(b) log²(uv),

where the sum runs over odd positive a,b,u,v with X<au≤2X, bv−au=2, and ab>D. Then

    Σ_(X<n≤2X) Λ(n)Λ(n+2) = 2C₂ X + T(X)/2 + o(X),

where C₂=∏_(p>2)(1−1/(p−1)²). Thus the open bound Δ=o(N²) is equivalent to T(X)=o(X) on dyadic blocks. There are no prime indicators anywhere in T. The genuinely moving constraint is uv=P(n)/(ab)≪X log^B X.

## Exact selector and unconditional polynomial sieve

Put Λ₂=μ*log². The identity Λ₂=Λ log+Λ*Λ follows by differentiating ζ twice and dividing by ζ. For odd n>1, n and n+2 are coprime, so

    Λ₂(n(n+2)) = 2Λ(n)Λ(n+2).

Indeed the product cannot itself be a prime power, and a nonzero convolution term must split it into two prime powers. Its two possible orders occur exactly when each original factor is a prime power. Even n contributes O(1) to the twin correlation.

For squarefree odd d, the congruence P(n)≡0 mod d has ρ(d)=2^ω(d) roots, and imposing n odd halves their density. Partial summation in the ρ(d) residue classes modulo 2d gives the short-divisor term as

    (1/2) ∫_X^(2X) Σ_(d≤D,d odd) μ(d)ρ(d)/d · (log P(t)−log d)² dt
    + O(D log³ X).

Here each residue has O(log² X) error, and Σ_(d≤D)ρ(d) restricted to squarefree d is O(D log D) by the divisor bound. The Euler product of F(s)=Σ_(d odd) μ(d)ρ(d)/d^(1+s) is ζ(1+s)^(-2) H(s), where H has absolutely convergent series across s=0 and H(0)=4 C₂. This follows from the factor (1−2p^(−1−s))/(1−p^(−1−s))² at odd p and the inverse square factor at 2. Therefore the three log moments of order 0,1,2 of μ(d)ρ(d)/d are 0,0,8C₂. The errors on truncating at D are smaller than any fixed negative power of log D: the coefficients of ζ(1+s)^(-2) are (μ*μ)(d)/d; Dirichlet's hyperbola decomposition and the classical zero-free-region Möbius estimate give log savings of every power in the summatory function of μ*μ. Partial summation and the absolute strip for H give the asserted log-moment tails. In particular the two zero moments remain negligible after multiplying by log² X and log X. The integral contributes 4C₂X+o(X).

For d>D split d=a b uniquely across the coprime n and n+2. Put n=a u, n+2=b v. Then μ(d)=μ(a)μ(b) and P/d=uv, precisely the stated determinant sum T. This uses neither BV nor a prime-pair asymptotic. Divide the exact selector identity by two and remove prime powers as before.

## Fixed rays disappear in the logarithmic problem, but short moving rays remain

On any fixed pair of odd quotients u,v, (u,v)=1 necessarily. Parametrize the determinant-two equation by

    (a,b) = (a₀+v j, b₀+u j),

then take the one parity of j giving odd a,b. The two affine forms are nonproportional: their cross determinant is ±2, or ±4 after the parity restriction. Their Möbius correlation is covered by [Tao's logarithmic two-point Elliott theorem](https://arxiv.org/abs/1509.05422) for these fixed forms; μ and λ have identical prime values for its nonpretentious hypothesis. The harmonic weight 1/n=1/(au) differs from a constant multiple of 1/j by O_(u,v)(j^−2). For every fixed quotient pair the condition ab>D is automatic on all sufficiently late dyadic blocks. Hence every fixed finite collection of these rays contributes o(log Y) when their summands are weighted by 1/n and accumulated up to Y. The same short-divisor evaluation with the weight 1/t has main term 4C₂ log 2 per dyadic block and summable or Cesàro-vanishing errors. This gives a precise obstruction even for the weaker logarithmic twin-prime asymptotic: all bounded-quotient rays can already be discarded; the missing mass must escape through growing quotients.

For uv comparable to or larger than X, the interval of j can have only one integer. Thus summing fixed-form estimates, even a large bank of them, does not provide the needed inter-ray cancellation. The displayed determinant sum is a separate analytic target, not the assertion that Tao's result settles it.

## Archive routes

- [Farey Gram-owner covariance](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/01-canon/theorems/THM-2596-modular-free-factor-farey-gram-owner-cocycle.md): determinant constraints define integer rays, but unmarking their owners hides the operation. Here the actual quotient pair is the owner.
- [The 24-tile Mondrian valuation bank](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/research/mondrian-24-aspect-exclusions-and-24-unit-seam.md): knowing a product or aspect is not the same as retaining its two factors. The small-side Euler product evaluates a coarse feature; the determinant rays need the two actual allocations.
- [The frieze eighth-wedge factoring diamond](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/research/frieze_wedge_factoring_certificates_and_alternation_seam_20261215.md): the integer determinant is stronger than the modular residue. Here it is exactly fixed at two before the weighted sum is taken.

This is an unconditional reduction to a prime-free comparison and a logarithmic fixed-ray cancellation, not a proof for the moving rays.
