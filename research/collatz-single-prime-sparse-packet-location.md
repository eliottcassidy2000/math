# One prime endpoint read locates sparse packet switches

The [slope-one moment wheel](https://github.com/eliottcassidy2000/math/blob/fe1dd0195475903a079849e743d02d9bc3e27731/research/collatz-slope-one-square-reads-macro-centroid.md) can turn successive digits into ordered moments. For a **sparse** set of switches there is another option: a single deliberately chosen prime sees the entire sparse location set even without forcing the slope to be one. For H equal-duration packets and at most D switched packets, fixed D≥1, one endpoint receipt modulo a prime
```
p = O_D(H^(2D))
```
suffices, given the initial receipt and the named two packet maps. In particular this is at most 2D·log₂H+O_D(1) bits, within a factor two of the information lower bound for fixed D. This is an existence guarantee for a chosen modulus and a finite packet family, not a gain for a fixed universal wheel or a Collatz convergence theorem.

## Distinct sparse polynomials survive a suitable prime

Use the two-hop cores A=(1,3) and B=(2,2) on either rail. Their common slope is λ=9/16 and their signed intercept difference δ is ±1/8. A primitive parity word for any prescribed block sequence lifts to actual positive integers on both rails; one common initial residue mod p can be imposed by CRT after the dyadic word is fixed. After H packets, subtract the all-A baseline computed from the initial receipt and divide by δ, a unit for p≠2. The read is exactly
```
Σ_(i∈S) λ^(H−1−i)  mod p,
```
where S is the set of B positions. The same reasoning works for fixed rational equal-duration maps whose common slope in lowest terms has denominator greater than one; exclude the primes dividing their denominators or their nonzero intercept difference.

If two distinct sparse patterns collide over the rationals, their difference is a nonzero polynomial in λ with coefficients in {−1,0,1}. Its leading coefficient is ±1, so the rational root theorem forbids λ=9/16 as a root. Modulo a prime one must avoid the numerators of these nonzero evaluations. Factor out the smallest occurring power of λ; primes 2 and 3 are already excluded. The normalized difference polynomial has nonzero constant term and at most 2D nonzero terms. There are O_D(H^(2D−1)) such normalized polynomials: the first index is zero and the other at most 2D−1 indices range up to H−1. After clearing the denominator of λ^degree, every numerator has logarithmic size O_D(H). Thus the logarithm of the product of all forbidden integers is O_D(H^(2D)). By the [Chebyshev prime-product estimate](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/), the log product of primes up to C_D H^(2D) exceeds it for C_D large enough. At least one such prime is not forbidden.

For that p, enumerate the Σ_(j≤D) binom(H,j) candidate subsets and match the receipt; there is exactly one. For fixed D this is a finite polynomial-size search in H, not an efficient decoder guarantee when D grows. Conversely an endpoint read distinguishing every sparse word needs at least log₂(Σ_(j≤D)binom(H,j)) = D log₂ H−O_D(1) bits. The same bound applies even if the endpoint starts from a known common receipt, because the different genuine finite words can all be realized with that receipt.

The conceptual difference from the [linear lower bound for fixed wheels](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9bb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md) is that the prime is chosen after the packet count/sparsity bound, not kept fixed across every scale. It preserves an ordered sparse polynomial instead of forcing away its slope.


## Unknown duration and the ternary break alphabet

The prime argument also applies to the [0/2/4 break cores with a common slope](https://github.com/eliottcassidy2000/math/blob/05a092e77c645b19b5119076e127cc750797f2b4/research/collatz-ternary-break-counter-common-modulus-unequal-macros.md), including unreported macro lengths. Write the neutral map as x↦λx+b, λ=243/2048, and the two nonneutral intercepts as b+δ and b+2δ. Let c=b/(1−λ), and impose x_start≡c mod p. This is a single ordinary CRT condition since p is chosen outside the finitely many primes obstructing the dyadic realization, c or δ. In the centered coordinate x−c, each core is a pure multiplication by λ plus its optional carry. Consequently the endpoint modulo p, after subtracting c and dividing by δ, is
```
Σ c_i λ^(t_i)  (mod p),       c_i ∈ {1,2}.
```
Here t_i is the actual number of core units after the marked core, not its macro ordinal, and no total duration is needed. A stated upper bound H on the total gives a finite ambient position set.

If at most D cores are marked, the same prime-product proof gives one prime p=O_D(H^(2D)) that recovers **all marked elapsed positions and their weights**, simultaneously for all schedules within that bound. Indeed a normalized difference polynomial has at most 2D terms, now with coefficients in {−2,−1,1,2}; its leading coefficient still cannot be divisible by the reduced denominator 2048, so its evaluation at λ is nonzero. All the same counts and size bounds apply. This gives at most 2D·log₂H+O_D(1) bits rather than needing separate large integers for each of the moments in the [sparse moment decoder](https://github.com/eliottcassidy2000/math/blob/8677d605da50d831730bc9254b3267c6287637cb/research/collatz-variable-macro-sparse-recovery-from-slope-one-moments.md). The advantage is shorter precision as a function of sparsity; the cost is a search over schedules and a deliberately selected prime rather than explicit Newton recovery. Neutral padding before the first marked core remains invisible, as it must with the centered start.
