# Quantitative scarcity of small squarefree kernels in the four forced Collatz strips

Let X bound the original quarter-phase parameter T, and let B≥2. On either rail, the number of T≤X for which **any** qualifying off-center product in the four forced strips 5546, 7611, 7544 or 7708 has squarefree part at most B is
```
O( B / sqrt(log(2B)) * (1 + log(2X)/log(2B)) ).
```
The implicit constant is fixed for these strips. Thus for each fixed ε>0, on a density-one set of T *every* qualifying off-center product on both rails has squarefree part greater than T(log T)^(1/2−ε). This conclusion also applies to the qualifying products in any fourteen-owner bank if such a bank exists at those T. It complements the [fixed-menu simultaneous obstruction](https://github.com/eliottcassidy2000/math/blob/57eceb697f2b3917d144a75340975e67b32fe7cd/research/collatz-quarter-phase-pell-two-rail-synchrony-genus-one.md) and does not contradict the [quadratic feedback constructions](https://github.com/eliottcassidy2000/math/blob/0c31f132daee2a45698ecafefac0e75331abfc2c/research/weil-collatz-quarter-phase-growing-squarefree-factor-feedback.md), which live on sparse parameter sets.

## Uniform count for one quadratic

For any one allowed offset use f(v)=a v²+b v+c=4P, where v=6144T+1, a>0, and Δ=b²−4ac is fixed, nonzero and nonsquare by the exact strip census. Put P=kz² with k squarefree and z≥0. Then
```
(2av+b)² − 16ak z² = Δ.
```
If ak is a square, the left factors over Z and the number of solutions is bounded by a divisor count depending only on Δ. Otherwise α=2av+b+4sqrt(ak) z is an algebraic integer in the real quadratic field Q(sqrt(ak)), with norm Δ. In the maximal order, there are at most τ(|Δ|) ideals of norm |Δ|, uniformly in k, by prime ideal factorization in a quadratic field. For a fixed principal ideal, all generators differ by units. These facts are standard consequences of ideal factorization and the unit theorem; see [Milne, Algebraic Number Theory](https://www.jmilne.org/math/CourseNotes/ant.html).

For positive v in the large-parameter range, α lies between 1 and O(X), independently of k. The positive fundamental unit ε_k is at least a constant times sqrt(k): the squarefree radicand of ak differs from k by bounded factors, and a nonrational quadratic unit has form (s+t sqrt(d))/2 with t a nonzero integer. Under the positive embedding, ε_k>1 and conjugate ±ε_k^(-1), so ε_k+1/ε_k≥sqrt(d). Thus the generators of one ideal in this range contribute O(1+log(2X)/log(2k)) possible values. Exceptional bounded k are harmless. This argument does not ask for a uniform upper bound on regulators or on the first positive solution.

## Sieve over possible squarefree parts

Outside the fixed primes dividing 2aΔ, a prime p dividing k gives f(v)≡0 mod p, so (Δ/p)=+1. The possible k therefore have prime factors only in a fixed exceptional set and the split half of primes for the nonprincipal quadratic character of Δ. The standard upper bound for a nonnegative multiplicative function (the Halberstam–Richert mean-value bound, e.g. in the [Granville–Soundararajan application](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9BE47DD2587F7A1078B1D9219B5B3F82/S0008414X00031552a.pdf/div-class-title-decay-of-mean-values-of-multiplicative-functions-div.pdf)) yields O(B/sqrt(log(2B))) eligible k: the split prime harmonic sum is (1/2) log log B + O(1) by Mertens in fixed arithmetic progressions.

For k≥sqrt(B) each such k contributes O(1+log(2X)/log(2B)). For k<sqrt(B) the trivial O(sqrt(B) log(2X)) bound is absorbed, since log(2B)^(3/2)/sqrt(B) is bounded. Sum over the finitely many phases and offsets on both rails. Substituting B=X(log X)^(1/2−ε) gives O(X/(log X)^ε) exceptions up to X. On [X/2,X] adjust the harmless constant in B and sum dyadic intervals, proving the density-one formulation.

## Shared growing square classes are also insufficient

One might try letting both classes grow while making them equal. This still cannot synchronize unbounded T. More generally, the class of the ratio P₊/P₋ (equivalently the product P₊P₋ modulo rational squares) must escape every finite set along unbounded simultaneous realizations in the four strips. If that relative positive squarefree class is g, then g f₊(v) f₋(v) is a square integer. For fixed g and offsets, this is the same smooth genus-one quartic as in the synchronization obstruction. Siegel applies even though the individual classes are not fixed. Thus equal growing classes are already ruled out; a variable-class construction needs genuinely growing *relative* squarefree kernel.

A small squarefree kernel is not the same as a balanced factorization. The theorem bounds the former, does not assert the latter at a typical T, and supplies no Collatz descent argument.

Research lenses: the [Gilbreath midpoint-wheel calculation](https://github.com/eliottcassidy2000/math/blob/b0dd783e0066f13030212e2e87daa146edcf45cc/research/gilbreath-odd-spacing-small-prime-windows-linear-radius.md) motivates filtering integer addresses by their allowable primes; the [local Frobenius single-prime-power fibers](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6bc51d3af5a78b582637cb207c8998113887c8f4/sources/artin-complex-single-prime-power-conductor-fiber-law.md) are a separate case where a stable invariant is counted before enumerating movable unit or residue data. The [original Pell construction](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md) supplies the fixed-norm change of variables.
