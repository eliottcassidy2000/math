# Rank-two wild relative Frobenius: exact paired midpoint counts

This is a **residue middle-shore** count, extending the tame midpoint of [Hardy's relative census](https://app.slack.com/archives/C0CR5PHT4LR/p1797948899449959). It assumes a nondegenerate trace pairing B on E=F_(p^(2n)), with σ=τ², satisfying B(σx,σy)=γ^(-1)B(x,y), where γ∈F_p^× is nonsquare in μ_m. Here p is odd, n=Pm, P=p^b, and (p,m)=1. This does not assert that every midpoint lifts to an actual integral collar order.

By the normal basis theorem E is free of rank two over F_p[X]/(X^n−1) with X acting as σ. Each primary factor Q of X^m−1 gives R_Q², R_Q=F_p[X]/Q^P a chain ring of length P with residue size q=p^deg Q. The adjoint sends X to γ^(-1)X^(-1), so the primary factors pair with their twisted reciprocals. None is self-paired: a root α would have to satisfy α^(1+p^i)=γ^(-1), impossible in μ_m for a nonsquare γ and odd p. The trace form therefore pairs opposite primary modules perfectly and pairs no others. A σ-invariant self-dual subspace is uniquely a choice of an arbitrary R_Q-submodule U of R_Q² per pair and its annihilator in the other primary. This assertion uses only nondegeneracy and primary decomposition, not a lift of B to characteristic zero.

## The exact factor and the free fraction

Use π=Q in R_Q. The Smith exponents of U are 0≤u≤v≤P, where P denotes a zero generator. If u=v there is exactly one U, namely π^uR_Q². If u<v, U contains π^vR_Q² and lies in π^uR_Q². Under π^uR_Q²/π^vR_Q² ≅ (R_Q/π^(v−u))² its image is precisely a free primitive line. Conversely every such line has the stated pair of exponents. There are (q+1)q^(v−u−1) lines: divide the number of primitive pairs by the number of units. Hence each reciprocal pair contributes

    T_P(q) = P+1 + (q+1) Σ_(d=1)^P (P+1−d) q^(d−1).

All paired counts multiply. At P=1 the factor is q+3, recovering the tame rank-two Gaussian sum. The paired midpoint is free across the two primary rings precisely when U is a direct summand, with (u,v)=(0,0),(P,P),(0,P). A free submodule of the free ambient module has only Smith exponents 0 or P; the annihilator of a direct summand is itself a direct summand. The free numerator is therefore 2+(q+1)q^(P−1). For p=3,n=6, γ=−1, there is one degree-one pair, P=3, and 38 of 76 midpoints are free.

For a uniform U let g=P−(v−u). For 0≤g<P the mass is proportional to (g+1)q^(-g) and, conditional on g, the allocation (u,P−v) is uniform on the g+1 splits. The equal-exponent case contributes P+1 choices at g=P. Thus as P→∞ the two margins converge jointly in TV to independent geometric variables on {0,1,…}, both with tail base 1/q. This is just the product weights q^(-u)q^(-(P−v)) on u+(P−v)<P, plus a terminal correction of order O(Pq^(-P)). The free fraction tends to (1−1/q)².

## Archive bridges

- [Paley-7 face lattice ternary charge](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/weil-paley7-face-lattice-smith-six-and-ternary-shore.md), where a rationally invisible shore survives in the Smith ledger.
- [1,1,1,5 Bott fiber mixed gluing](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/metagraph-four-fibers-bott-free-lift-two-mixed-generators.md), which separates existence of isotropic gluings from free ones.
- [Tetrahedral diagonal annihilator](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/01-canon/theorems/THM-4362-tetrahedral-diagonal-annihilator-and-sharp-depth-threshold.md), which uses a named depth-indexed functional rather than discarding the depth when passing to its kernel.
