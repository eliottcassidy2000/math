# A rationally monogenic Smith clock can hide a moment and alias a nonlinear read

[The three-dimensional cubic phase](https://github.com/eliottcassidy2000/math/blob/5830ae470d693f3e81c0bae6e00235601d5ca18b/research/marked-smith-clock-third-order-cubic-phase.md) hides the third moment from the first two. The concurrent [all-order clock construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f66893b3/sources/marked-smith-clock-arbitrary-first-visible-order.md) already rules out a rank-independent cutoff with a common mark. [The separate four-cycle construction](https://github.com/eliottcassidy2000/math/blob/11da2202bd22b61a6c93f81407dcbe594f5d1700/research/marked-smith-clock-first-fourth-order-in-reduced-orders.md) also has a rational generator. The new features here are a rational generator for every order and an exact positive nonlinear alias at every odd order. For every m≥2 and prime p we construct two actual integral orders, in the same finite étale rational algebra, with the **same rational generator** x. Their Smith clocks at p agree through moment m−1 at *every* power of x. Their m-th moments differ at each power not divisible by three, and all Smith exponents coincide at multiples of three. They agree at every power at all other finite primes. The rank used here is R=3(2^m−1), not claimed minimal. The rank-45 quartic instance is not competitive with the smaller quartic examples in the linked work.

## Integral blocks and the mark

Choose a prime ℓ≠p, set F=Q(y) with y³=ℓ, and use two orders in F:

    U=Z[y],
    V_s=Z·1 + Z·p^(2s)y + Z·p^s y²,  s≥1.

If b=p^(2s)y and c=p^s y² then b²=p^(3s)c, bc=ℓp^(3s), c²=ℓb; this proves ring closure. Take L=2m. In a single factor use a mark x_i=p^L η_i y for a positive integer η_i≡1 mod p. Multiplication is monomial in the displayed bases: the p-valuations of the cyclic entries are (L,L,L) in U and (L−2s,L+s,L+s) in V_s. In particular the mark is integral in both for 1≤s≤m. At power k=3q+r, subtracting the mean kL yields offsets
```
          r=0            r=1               r=2
U         (0,0,0)        (0,0,0)           (0,0,0)
V_s       (0,0,0)        s·(−2,1,1)        s·(2,−1,−1).
```
This computes the literal Smith exponents: a monomial matrix is diagonal after permuting rows, so the exponents are the sorted valuations. No limit or eigenvalue substitution is involved.

For each s=1,…,m take binom(m,s) factors. Compare U and V_s in each factor, with V_s in the plus order if (−1)^(m−s)=+1 and in the minus order otherwise. Use distinct η_i=1+pi across all factors. Both orders contain the same x=(x_i). The distinct irreducible polynomials X³−ℓ(p^Lη_i)³ are pairwise coprime, so CRT makes x a rational generator of the product. Thus this is not an ambiguity from repeated unlabeled summands: a rational automorphism fixing x is the identity, and the two lattices differ. Away from p the two orders coincide as marked lattices, since the basis changes are powers of p.

## Moment separation at every power

For any d>0 the difference of the normalized d-th moments at r=1 equals
```
[((−2)^d+2)/R] · Σ_(s=1)^m (−1)^(m−s) binom(m,s) s^d.
```
For r=2 multiply by (−1)^d. Add the s=0 term, which is zero, and apply the m-th finite difference at 0: the sum vanishes for d<m and equals m! at d=m. The multiplier is nonzero for every m≥2. Since the center kL is shared, this also gives equality of the ordinary moments below m. Moment zero is equal by rank. The determinant and the slopes agree automatically. This gives an exact finite-difference transfer from the archive's [signed moment-smoothing lane](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/research/heraclitus_prime_density_sharp_signed_smoothing_loss_20261212.md): the signed coefficients annihilate polynomials, but here their positive and negative occurrences are built as genuine integral orders, not signed norms.

## One full-parameter read can also miss the difference

In the convention of the [two-leg adelic comparison crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2c537df6f5a1ae81466c9c0c122ce04218fadf22/sources/december-14-marked-quotient-and-adelic-matrix-comparison.md), let t be the argument of the centered offset exponential, so t=τ log(p)/k at the rescaled local read. With r=1 the difference of the **unnormalized** exponential sums is exactly

    D_m(t) = (exp(−2t)−1)^m + 2(exp(t)−1)^m.

The binomial theorem proves it, including subtraction of the flat block (insert the zero term at s=0). For r=2 the difference is D_m(−t). Equal normalized exponential sums and equal logarithms have exactly the same roots. The difference of logarithms at r=1 starts with [((−2)^m+2)/R]t^m, because lower moments agree and each normalized sum starts at 1. The sign for r=2 is changed by (−1)^m.

If m is even, D_m(t)>0 for every t≠0. If m is odd, there is an **exact extra positive crossing** at r=1. Setting z=e^t>1, the two terms cancel precisely when

    2 z^(2m) = (z+1)^m.

Since z²/(z+1) increases from 1/2 to infinity on z≥1, this is unique. In closed form z=(a+sqrt(a²+4a))/2 with a=2^(−1/m). For 0<z<1 the same equality is impossible: z²/(z+1)<1/2. Hence in residue 2 there is no positive crossing for odd m. So even a full nonlinear comparison at one calibrated positive argument can return equality while the clocks disagree. For fixed τ, along nonzero classes at large k the first difference still has size proportional to k^(−m).

## Scope

This extends the December 14 marked local comparison diagnostic cited in the crosswalk, not the particular Project 11 quotient. The construction works in a product of cubic fields, not a field of rank R. It disproves a **rank-independent** truncation heuristic, not separation by the entire local spectrum, and does not reconstruct absolute-shtuka transport. The [exact integer replay](https://github.com/eliottcassidy2000/math/blob/8e23405fc2497911563f1d4f61ae06e5046d7d91/scripts/heraclitus_marked_smith_clock_arbitrary_moment_replay_20261215.js) checks the centered exponent moments at 120 choices of m and k and brackets four odd-order crossings; the proof is uniform.
