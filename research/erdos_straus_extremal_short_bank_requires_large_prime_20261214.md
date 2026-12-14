# Sharp short Type II banks cannot saturate at polynomial prime height

Fix a numerator m≥4. Let S_p(K) count ordered Type II witnesses in rows 1≤Y≤K<p, as in the [sharp short-window theorem](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md). For sufficiently large K depending on m,
`S_p(K)=K+⌊K/m⌋` implies `p ≥ exp(exp(log K/(40 log log K)))`.
In fact, below this prime height there is a deficit of at least a constant times K/log K from the sharp ceiling. This is a height constraint on maximizing all short Type II rows, not a proof of Erdős–Straus existence, nor a claim about the typical prime.

## An exact two-residue chart on prime-index rows

Take Y=mℓ for prime ℓ, and D=m²ℓ−1. The [inverse Pell atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/reverse-pell-collision-branches.md) and [exact ordering test](https://github.com/eliottcassidy2000/math/blob/ff43946c3c6ccca49389ee0a20613b3e00b7987c/research/erdos_straus_pell_ray_ordering_cutoff_and_cubic_quintic_terms_20261214.md) reduce every doubled row to Y=mU s_j z_j. For j≥1, both s_j and z_j exceed 1, so Y/m is composite. Thus this marked row has only the ordinary rung, and its colliding divisors are g and g mY, where g|ℓ. For the two available multipliers one obtains these **necessary and sufficient** tests for an ordered double at this row:

| g | congruence | ordering |
|---|---|---|
| 1 | D divides p+m | p≥m(mY−2) |
| ℓ | D divides mp+1 | p≥mℓ(mY−2) |

Indeed the residue condition is p≡−mg mod D, and m²ℓ≡1 mod D changes the second congruence into mp+1≡0. As a result, the private prime factors of all doubled marked rows must live in just two integers, p+m and mp+1, for the entire interval. This constraint does not use independence of primes or the ordering lower bound. In particular, polynomially large p cannot saturate just by spreading rows between the two residues.

## Elementary supply of distinct large prime factors

Set X=K/m, H=m²X and B=exp(log X/(32 log log X)). At least cX/log X primes ℓ lie in (X/2,X] by the prime number theorem. All D=m²ℓ−1 are distinct. Only o_m(X/log X) of these D can be B-smooth, by the following elementary estimate. Set σ=1−1/log B. Counting positive smooth integers by a weighted Euler product gives
`Ψ(H,B) ≤ H^σ ∏_{q≤B}(1−q^(−σ))^(−1)`,
where q ranges over primes. For sufficiently large X, σ≥3/4, so the higher powers in the logarithm of the product have bounded sum. Also q^(−σ) ≤ e/q for q≤B. Applying the convergent Euler product to ζ(1+1/log B) gives `Σ_{q≤B} 1/q ≤ e log(1+log B)`, since q^(−1−1/log B) ≥ 1/(eq) and the elementary integral bound for ζ applies. Consequently `Ψ(H,B) = O_m(X(log X)^(e²−32)) = o_m(X/log X)`.

For each remaining row choose any prime factor q>B of D. For a given q, since gcd(q,m)=1 its marked ℓ's lie in a single congruence class mod q, hence at most X/q+1≤2X/B rows choose it. If at least half of the nonsmooth marked rows double, their chosen factors supply at least a constant times B/log X distinct primes, all dividing (p+m)(mp+1). Taking logarithms,
`log((p+m)(mp+1)) ≫_m B log B/log X ≫_m exp(log X/(32 log log X))/(log log X)`.
For all sufficiently large K this forces `log p ≥ exp(log K/(40 log log K))`. If instead p is below that threshold, at least half the remaining prime-index rows cannot double. Every such row loses at least one witness from its individual cap of two; the other rows never exceed their own caps. This proves the claimed deficit. In particular the Haar correction or the fixed-K CRT construction should not be interpreted as a uniform-in-height realization of the extremizer.

The mechanism is distinct from the summed Pell tail: reserve prime-index rows to remove all nonordinary branches, then read a growing register of **distinct** modulus factors. A separate exterior bound on the integer carrying that register is what forces the deficit.

## Stronger transfer: the full Bombieri–Vinogradov range of carrier factors

Using [Bombieri's large-sieve theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346), the necessary ambient prime height improves: **for every fixed 0<θ<1/2, if p≤exp(K^θ), the ceiling loses at least c(m,θ)K/log K witnesses for all sufficiently large K.** Thus saturation requires p>exp(K^θ) for every fixed θ<1/2. This strengthens the preceding elementary estimate.

Fix θ<α<β<1/2 and X=K/m. Use the prime carrier moduli q in [X^α,X^β] not dividing m, and exclude any q dividing F=(p+m)(mp+1). When p≤exp(K^θ), log F=O_m(X^θ), so the number of excluded q is O_m(X^θ/log X) and their reciprocals sum to o(1). By the prime Mertens theorem the remaining q's have Σ 1/(q−1)=log(β/α)+o(1).

For each retained q use the reduced class ℓ≡m^(−2) mod q. Bombieri–Vinogradov at the two cutoffs X/2 and X, with level X^β below its range, says that the sum over these q of the absolute errors from the progression main terms is O_A(X/(log X)^A). It applies to any subset of the q's, even the subset chosen by p, because it bounds the full sum of absolute errors. Therefore the number of incident pairs (q,ℓ) with ℓ prime in (X/2,X] and q|m²ℓ−1 is asymptotic to log(β/α)·X/(2 log X). Every such ℓ is an undoubled row: its q does not divide F. Each ℓ is counted O_α(1) times since its carrier integer is ≤m²X and each named factor is ≥X^α. The resulting number of undoubled rows is ≫_(m,θ) K/log K as asserted. This reuses the absolute progression-error idea from the [moving-window mean calculation](https://github.com/eliottcassidy2000/math/blob/022ed690114eaa1be2a246de232e57588e05cbdb/research/erdos_straus_type_ii_moving_prime_mean_bombieri_vinogradov_20261214.md), but applies it to the missing carriers for a *single arbitrary ambient prime*, not to an average over ambient primes.

A near-endpoint variant uses carriers q in [V/2,V] with V=X^(1/2)/(log X)^B and B sufficiently large for the Bombieri–Vinogradov error O(X/(log X)^4). Their reciprocal sum is asymptotic to (log 2)/log V. If log F≤cV for a sufficiently small absolute c, their deleted reciprocal sum is at most 2 log F/[V log(V/2)] and leaves a positive fraction of that mass. The same incidence argument now gives a deficit ≫_m K/(log K)² and forces log p ≫_m √K/(log K)^B for saturation.

## Unconditional exponent 0.6265 from linear polynomials at prime arguments

The relevant polynomial is **m²T−1 at primes**, not an ordinary shift T−1. [Nath–Jha, Theorem 1.2 and its proof](https://arxiv.org/pdf/2106.06782#page=9) apply to this primitive irreducible linear polynomial and give a constant c_m>0 such that for all large X at least c_m X/log X primes ℓ≤X have a prime factor of m²ℓ−1 exceeding ℓ^δ, with δ=0.6265. Discard ℓ≤ηX for a small fixed η=η(m)>0 using the prime number theorem; at least c_m X/(2 log X) marked primes remain. For each, name one prime factor q>(ηX)^δ=:V. This is a single marked carrier, not a product with multiplicities.

If the row doubles, its named q divides F=(p+m)(mp+1). The number of different such q is at most log F/log V. Each q can be named by at most X/q+1≤2X/V rows, because ℓ sits in the unique reduced class m^(−2) modulo q. Therefore the number of doubled rows among these marks is at most 2X log F/(V log V). If log p≤c K^δ for a sufficiently small c=c(m)>0, that bound is less than half the number of marked primes. The remaining rows each lose a witness. Thus, uniformly for p below this height, the ceiling loses ≫_m K/log K witnesses, and **exact saturation forces log p ≥ c(m) K^0.6265** for sufficiently large K.

At exact saturation alone, the same exponent follows immediately from Nath–Jha Theorem 1.1 since the lcm of all m²ℓ−1 divides F. The large-factor argument is what makes the result stable under the deletion of a positive fraction of the marked rows. A theorem only for the shift ℓ−1 would not suffice for fixed m≥4. Under Elliott–Halberstam the preceding direct carrier-incidence argument would give a deficit of order K/log K below exp(K^θ) for every θ<1, still without proving pointwise first-witness existence.
