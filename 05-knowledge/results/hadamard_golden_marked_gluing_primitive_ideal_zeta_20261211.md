# A marked transport count that is literally a Dedekind zeta quotient

Return to the [Fibonacci phase gluing test](https://github.com/eliottcassidy2000/math/blob/e2843226f04312b0951c21a49c44147fffb79e9a/05-knowledge/results/hadamard_absolute_shtuka_rank_two_phase_bezout_uniformity_20261211.md). For the lone transport A=[[2,1],[1,1]], the integral marked lattices of index d correspond to roots u of u²−u−1 modulo d. They are automatically units. Count each phase, not just the indicator that a level is supported.

Let K=Q(√5), φ=(1+√5)/2, and χ=χ_5. The phase u maps to the ideal (d,φ−u) of norm d, and this is a bijection with primitive integral ideals of norm d, meaning not divisible by any rational integer >1. Indeed the displayed ideal is the kernel of the evaluation map Z[φ]→Z/d. At a split p, a primitive ideal can include just one of the two primes, to any exponent, and a simple root specifies exactly that side. At an inert p, no prime over p can occur. At 5 the only allowed exponent of the ramified prime is one, equivalent to the unique double root modulo 5 which does not lift modulo 25 (complete the square). The local specifications combine independently by CRT.

Writing A(d) for the number of phases and B(d)=1_{A(d)>0}, this proves the exact series, for Re(s)>1,

    Σ A(d)d^(-s) = ζ_K(s)/ζ(2s) = ζ(s)L(s,χ)/ζ(2s).

The factor ζ(2s) removes a rational divisor of the ideal; omitting it would count a different lattice model. In contrast,

    [Σ B(d)d^(-s)]²
      = ζ(s)L(s,χ) (1+5^(-s))²(1−5^(-s))
          · ∏_(χ(p)=−1) (1−p^(-2s)).

The split p factors on the left reflect mere existence; on the right their square matches the two linear factors of the ideal zeta function. Every inert factor is cancelled, and the displayed finite correction supplies the unique ramified choice.

## Abundance depends on what is counted

The marked summatory count is (L(1,χ)/ζ(2))X+O(√X log(2X)). To see the error directly, Dirichlet hyperbola and bounded partial sums of χ give Σ_(n≤Y)(1*χ)(n)=L(1,χ)Y+O(√Y). Convolve with μ on squares, summing the errors O(√X/k) for k≤√X and bounding the tail of the absolutely convergent main term.

The unmarked number of admissible levels through X is asymptotic to C X/√(π log X), by [Selberg–Delange](https://arxiv.org/abs/2010.12929) with exponent 1/2. Here C is the positive square root of the non-ζ factor of the squared series at s=1. The remaining Euler product is absolutely convergent and nonzero near 1; fixed character L(s,χ) has the classical zero-free region required for the square-root branch in the method. Thus a positive linear supply of marked glues lives on a zero-density set of levels. Forgetting the phase is enough to change the singularity, not just its constant.

## General finite geometric phase sets

For a marked integral transport bank whose geometric full-support phase scheme is a finite reduced set, remove finitely many bad primes, so its reduction is finite étale. If m_p is the number of Frobenius-fixed geometric phases at p, each lifts uniquely to every p^k, and the marked Euler factor is 1+m_p x/(1−x) with x=p^(-s). If K_1,…,K_b are the fields of its Galois orbits, the product of their good-prime Dedekind zeta factors has the same linear coefficient m_p at every good prime. Consequently the marked Dirichlet series is the product of those partial zeta functions times an Euler correction absolutely convergent for Re(s)>1/2. At s=1 the correction is positive, so the marked pole order is precisely b. The unmarked prime-side read instead depends on whether Frobenius fixes *any* point, not how many.

This supplies an arithmetic explanation for why tracking one residue phase rather than merely successful levels can change a zeta-like analytic invariant. It does not identify an L-function of an absolute shtuka. Replay: `03-artifacts/scripts/hadamard_golden_gluing_zeta_replay_20261211.js` checks 1,600 levels (416 phases on 184 levels).
