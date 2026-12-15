# Which periodic masks preserve bounded Berggren shell discrepancy?

The [single-residue thinning theorem](https://github.com/eliottcassidy2000/math/blob/044845a780115bd52f21985b181f55795b0c9b35/research/berggren-shell-discrepancy-thinning-and-mean-square.md) keeps one shell per period. Here keep a *nonempty set* R of residue classes modulo q and sum their centered counts together. In particular two individually unbounded thinnings can cancel exactly.

Take the [rank-one interval code and twist converse](https://github.com/eliottcassidy2000/math/blob/d66efaf05af02ecaadf748b521fb2effae47b77e/research/ramanujan_berggren_rank_one_shell_rotation_bounded_discrepancy.md): the circle rotation is θ_D and the one-parent interval has universal length β. On D=3, β≡k₀θ₃ mod 1, with signed odd nonzero k₀. The selection is a fixed mask on **shell indices**, not a mask on actual numerical height, tree depth, or Fermat rungs.

**Classification.** On −3, aggregate discrepancy stays bounded on all intervals iff R+k₀=R in Z/q. Write g=gcd(q,k₀). The good masks are exactly unions of classes modulo g. The smallest nonempty good mask has q/g phases, and there are 2^g−1 nonempty good masks. With s selected classes modulo g the discrepancy on whole blocks is at most s|k₀|/g (plus a bounded endpoint-convention term). For a valid general finite window at most two partial blocks need be added. On every other soluble rank-one twist, no nonempty periodic mask is bounded. In both failure cases the average over lengths of the mean-square discrepancy over starting blocks tends to infinity. Frequency among selected positions stays β.

## Bounded masks: match the whole jump polynomial

Translate the interval to [0,β). With h(x)={x}, its centered indicator is h(x−β)−h(x) off endpoints. Put z for translation by θ₃ and P_R(z)=Σ_(r∈R) z^r. The whole-block observable is
```
G = (z^(−k₀)−1)P_R(z)h;
the block step is z^q.
```
The integer Laurent polynomial (z^(−k₀)−1)P_R is divisible by z^q−1 precisely when reduction modulo z^q−1 gives zero, i.e. when R−k₀=R. In that case the quotient applied to h is a real bounded transfer; summation over blocks telescopes. More explicitly each selected coset modulo g contributes z^a(1+z^g+⋯+z^(q−g)) to P_R, so the quotient has |k₀|/g monomials of one sign per coset. Since each h lies in [0,1), the oscillation is bounded by that coefficient sum. Single-residue thinning recovers the criterion q|k₀. For q=2 both individual phases are unbounded, but pooling them is exactly the full bounded count.

## Unmatched phases force divergent average variance

For irrational θ set α=qθ and S_N(x)=Σ_(i=0)^(N−1) G(x+iα). At every fixed N, averaging S_N² over starting blocks of the actual dense orbit gives its circle integral by Riemann integrability. Parseval and a length Cesàro average on each finite frequency set show that average variance diverges whenever
```
Σ_(j≠0) |Ĝ(j)|² / |exp(2πijα)−1|² = ∞.
```
Indeed the numerator multiplier |exp(2πijNα)−1|² has Cesàro mean 2 for each j≠0.

For D=3 and an unmatched mask, choose a qth root ζ≠1 where (ζ^(−k₀)−1)P_R(ζ)≠0; such a root exists by squarefreeness of z^q−1. For any large convergent denominator b of θ₃, its rational grid allows some 0≤j<b with jθ₃ within 3/(2b) on the circle of arg(ζ)/(2π): the rational grid is 1/b-spaced and replacing the angle by the convergent shifts that grid by less than 1/b. These j tend to infinity along a subsequence, since no fixed multiple maps to this nontrivial root. The Fourier transform of h has magnitude 1/(2π|j|). On this subsequence the mask multiplier stays bounded away from zero, while the denominator is O_q(1/b); since |j|≤b, each such summand is bounded below by a positive constant. This proves divergence without an elliptic logarithm estimate.

For D≠3, finiteness of the series would furnish a real L² transfer F by Fourier inversion, with F(x+α)−F(x)=G(x). Exponentiating gives a nonzero measurable rotation eigenfunction with eigenvalue exp(−2πi|R|β), since G is integer-valued minus |R|β. Hence |R|β∈Z(qθ_D)+Z. The [transport and quadratic conjugation argument](https://github.com/eliottcassidy2000/math/blob/d66efaf05af02ecaadf748b521fb2effae47b77e/research/ramanujan_berggren_rank_one_shell_rotation_bounded_discrepancy.md#exact-converse-only-3-has-bounded-discrepancy) applies unchanged to the nonzero multiple |R| of its rational nontorsion endpoint difference. This contradicts anti-invariance of the transported twist generator. Thus variance diverges here as well. There is no conclusion about a uniform divergence rate or every length individually.

## Distinct archive mechanisms

The [Christoffel rotation clock](https://github.com/eliottcassidy2000/math/blob/e256288fef3731022be6c73b8bc0901087aa7f02/01-canon/theorems/THM-4716-balanced-collatz-cycles-are-three-smooth-ladders-and-are-free.md) suggests keeping the signed endpoint step rather than only frequency. The [sparse analytic delay quotient](https://github.com/eliottcassidy2000/math/blob/15b427c9d92642c308381c5379ef2dda4bdf7a80/research/fermat-sparse-analytic-delay-bank-exact-root-quotient-and-smith-tariff.md) also uses roots of unity, but there they are indistinguishable parent ratios rather than poles that must cancel. Finally the [Gilbreath periodic sign screen](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md#the-same-address-test-on-an-actual-gilbreath-collar) keeps a shared period address too. A complete phase-mask cancellation here does not prove periodicity or any run bound for actual primes there.
