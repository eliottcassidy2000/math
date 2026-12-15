# All-arity denominators have an exact slope and a finite periodic register

The [marked-integral-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates scalar agreement from missing precision in products. The [projective guard test](https://github.com/eliottcassidy2000/math/blob/388305cfef0d3ad129d7596bb087742bc703c010/research/projective-multilinear-integral-comparison-exact-guards.md) gives a concrete rank ceiling and an exact guard above it. This note determines what persists for *any* marked comparison of finite étale algebras. It tests the additional type of transport that the [Project Zeros scalar caller](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3960402e68d87476d4fc2e033450c769c09559bb/sources/heraclitus-project-zeros-fano-multiplication-tensor-dyadic-tradeoff-20261215.md) does not supply.

## Exact local criterion and slope

Let A be a finite étale algebra over Q_p and let x_1,…,x_d be a named basis whose Z_p-span L contains 1. Allow a second full lattice Y for the output with fixed coordinates. The direct r-fold guard g(r) is the least integer g≥0 such that p^g times every r-fold product of named inputs belongs to Y. Take a finite splitting field E, with uniformizer π and ramification e. Let S be the matrix of all embedding coordinates of the x_i in the splitting A⊗E ≅ E^d. Define

    u = max_{i,j}(−v_π(S_ij)),  σ=u/e.

Since 1 belongs to L, u≥0. Then

1. g(r)=rσ+O(1).
2. The bounded additive correction g(r)−rσ is eventually periodic in r.
3. g(r) is bounded for every arity iff L is contained in the integral closure of Z_p in A. No condition on Y beyond being a fixed full lattice is needed for boundedness. If Y=L, guard zero for all arities instead means L is an order (unital and multiplicatively closed).

## Why a fixed finite register suffices

Let R be the linear map from splitting coordinates to named output coordinates over E. For an input word I of length r let z_I be the pointwise product of the r columns of π^u S. Its entries are integral. The genuine output is π^(−ur) R z_I. Write

    h_r=min_{I,j} v_π((R z_I)_j).

A fixed lower bound for h_r is the minimum valuation of a coefficient of R. To bound it above, pick an input column with some coordinate of π^u S a unit and use the word repeating that column. Its z_I always has a unit coordinate. Applying R^−1 shows min_j v_π((R z_I)_j)≤−min_{i,j}v_π((R^−1)_ij), a constant. Thus g(r)=max(0,(ur−h_r)/e), because the unnormalized outputs have rational p-adic coordinates. The integer h_r is determined by z_I modulo a fixed π^K: choose K so K plus the lower bound for the coefficients of R exceeds the upper bound for h_r.

Store all possible z_I residues at length r in the finite set (O_E/π^K)^d. The update multiplies that set coordinatewise by each normalized basis column and takes the union. This one deterministic finite update is eventually periodic, so h_r is too. When u>0 the max with zero eventually disappears. When u=0 nothing grows and the remaining max is periodic. The division by e accounts for fractional slopes rather than discarding them. This register is not claimed to be minimal, but a fixed precision works at every arity after the deterministic drift is removed.

For example in Q_p(π), π^e=p, take both marked lattices spanned by 1,π^−1,…,π^−(e−1). Multiplying basis elements adds their nonnegative exponent magnitudes. Division with remainder by e gives exactly g(r)=floor(r(e−1)/e), including the real fractional slope and its periodic correction. In the split algebra the slope is just the largest negative entry valuation of the inverse input comparison; this recovers the limiting slope of the projective entry calculation without using incidence counts.

## Global denominator and the unbounded-direction test

For rational marked frames in a finite étale number algebra, only finitely many p contribute: clear denominators once and use a common integral order outside those primes. Thus the least global clearing integer D_r satisfies

    log D_r / r → Σ_p σ_p log p,

and D_(r+P)/D_r is constant for all sufficiently large r for a common period P. This is an exact denominator cost; it asserts no archimedean height control for an integral witness. For two split marked bases compared by a unit-preserving matrix T, charging the direct product in both directions is uniformly bounded across arity iff both T and T^−1 are integral. One-sided correction may be possible without a two-sided integral comparison. The uniform bound is a property of the integral lattice under *all* powers, not of trace equality, nor of the existence of Frobenius lifts. That is the proposed reconstruction test rather than an absolute shtuka.
