# Sharp short Type II banks cannot saturate at polynomial prime height

Fix a numerator m≥4. Let S_p(K) count ordered Type II witnesses in rows 1≤Y≤K<p, as in the [sharp short-window theorem](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md). For sufficiently large K depending on m,
[
 S_p(K)=K+lfloor K/mfloor
 quadLongrightarrowquad
 pge exp!left(exp!left(\frac{log K}{40loglog K}ight)ight).
]
In fact, below this prime height there is a deficit (gg_m K/log K) from the sharp ceiling. This is a height constraint on maximizing all short Type II rows, not a proof of Erdős–Straus existence, nor a claim about the typical prime.

## An exact two-residue chart on prime-index rows

Take Y=mℓ for prime ℓ, and D=m²ℓ−1. The [inverse Pell atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/reverse-pell-collision-branches.md) and [exact ordering test](https://github.com/eliottcassidy2000/math/blob/ff43946c3c6ccca49389ee0a20613b3e00b7987c/research/erdos_straus_pell_ray_ordering_cutoff_and_cubic_quintic_terms_20261214.md) reduce every doubled row to Y=mU s_j z_j. For j≥1, both s_j and z_j exceed 1, so Y/m is composite. Thus this marked row has only the ordinary rung, and its colliding divisors are g and g mY, where g|ℓ. For the two available multipliers one obtains these **necessary and sufficient** tests for an ordered double at this row:

| g | congruence | ordering |
|---|---|---|
| 1 | D divides p+m | p≥m(mY−2) |
| ℓ | D divides mp+1 | p≥mℓ(mY−2) |

Indeed the residue condition is p≡−mg mod D, and m²ℓ≡1 mod D changes the second congruence into mp+1≡0. As a result, the private prime factors of all doubled marked rows must live in just two integers, p+m and mp+1, for the entire interval. This constraint does not use independence of primes or the ordering lower bound. In particular, polynomially large p cannot saturate just by spreading rows between the two residues.

## Elementary supply of distinct large prime factors

Set X=K/m, H=m²X and B=exp(log X/(32 log log X)). At least cX/log X primes ℓ lie in (X/2,X] by the prime number theorem. All D=m²ℓ−1 are distinct. Only o_m(X/log X) of these D can be B-smooth, by the following elementary estimate. Set σ=1−1/log B. Counting positive smooth integers by a weighted Euler product gives
[
 Psi(H,B)le H^sigma prod_{qle B}(1-q^{-sigma})^{-1},
]
where q ranges over primes. For sufficiently large X, σ≥3/4, so the higher powers in the logarithm of the product have bounded sum. Also (q^{-sigma}le e/q) for q≤B. Applying the convergent Euler product to ζ(1+1/log B) gives (sum_{qle B}1/qle elog(1+log B)), since (q^{-1-1/log B}ge e^{-1}/q) and the elementary integral bound for ζ applies. Consequently (Psi(H,B)ll_m X(log X)^{e^2-32}=o_m(X/log X)).

For each remaining row choose any prime factor q>B of D. For a given q, since gcd(q,m)=1 its marked ℓ's lie in a single congruence class mod q, hence at most X/q+1≤2X/B rows choose it. If at least half of the nonsmooth marked rows double, their chosen factors supply (gg B/log X) distinct primes, all dividing (p+m)(mp+1). Taking logarithms,
[
 log((p+m)(mp+1))gg_m B,\frac{log B}{log X}
               gg_m \frac{exp(log X/(32loglog X))}{loglog X}.
]
For all sufficiently large K this forces (log pgeexp(log K/(40loglog K))). If instead p is below that threshold, at least half the remaining prime-index rows cannot double. Every such row loses at least one witness from its individual cap of two; the other rows never exceed their own caps. This proves the claimed deficit. In particular the Haar correction or the fixed-K CRT construction should not be interpreted as a uniform-in-height realization of the extremizer.

The mechanism is distinct from the summed Pell tail: reserve prime-index rows to remove all nonordinary branches, then read a growing register of **distinct** modulus factors. A separate exterior bound on the integer carrying that register is what forces the deficit.
