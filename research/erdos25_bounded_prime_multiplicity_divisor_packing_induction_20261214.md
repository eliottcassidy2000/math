# Erdős #25: natural density for bounded prime multiplicity

Fix a finite core of primes, with core parts dividing one fixed integer B. Suppose the outside parts u of all selected moduli have **uniformly bounded Ω(u)**, counting prime factors with multiplicity. Then arbitrary residue labels and arbitrary finite activation times Tₘ≥m give a survivor set of natural density equal to its unactivated profinite Haar mass. In particular this holds with no core for every bounded-almost-prime family. The prime-support overlap graph or hypergraph is unrestricted.

For polynomial-root labels the outside exponents can instead be completely unbounded, provided the number of distinct outside primes is bounded. Arbitrary systems of unbounded outside complexity remain open. This argument combines the [divisor energy identity](https://github.com/eliottcassidy2000/math/blob/21bd9425cde0bb80e65e8b6141c481ca4565c25b/research/erdos25_divisor_energy_unbounded_prime_supports_20261214.md) with the [summable-cover packing method](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md). The latter still separately permits arbitrary powers at rank two even for unrelated residues.

## 1. Pack against all addressed nonunit divisors

Condition on n≡c mod B. Compatible rows in the integer coordinate (n−c)/B are single residue classes e with outside modulus uₑ and Haar mass wₑ=1/uₑ. A compatible pure-core row kills the stratum eventually, so assume none. In a finite row set allocate masses xₑ≥0 such that, for every d>1 and residue a mod d,
```
L(d,a) := Σ_(e: d|uₑ, row residue ≡a mod d) xₑ ≤ 1/d.
```
The constraint at the full modulus forces xₑ≤wₑ, even with repeated outside parts. Let W=Σ xₑ and Z=Σ (xₑ/wₑ)·1ₑ. For a compatible pair, its contribution to Var Z is xₑx_f(gcd(uₑ,u_f)−1); for an incompatible pair it is negative. Using gcd−1=Σ_(d>1 dividing gcd) φ(d), and charging all pairs consistent mod d even if they fail compatibility at a larger gcd, gives
```
Var Z ≤ Σ_(d>1) φ(d) Σ_a L(d,a)²
      ≤ Σ_e xₑ Σ_(d|uₑ,d>1) φ(d)/d
      ≤ (2^k−1) W,                       k = sup Ω(u).
```
If finite packings have unbounded W, Haar avoidance of suitable finite prefixes tends to zero by Chebyshev. Every finite prefix is eventually periodic, so delayed avoidance has natural density zero in the stratum, not just Haar measure zero.

## 2. Bounded packing forces a summable addressed cover

Otherwise put L=sup of the finite packing objectives. Finite LP duality gives nonnegative charges y(d,a) with cost Σ y(d,a)/d≤L, so that every row has total charge at least one over its addressed nonunit divisors. Clip each charge to one, extend by zero, and take a diagonal limit over increasing finite row sets. Each row uses at most 2^k−1 coordinates, and every finite partial cost stays bounded by L. Thus the limiting constraints all hold and its total cost is finite.

Select the divisors with y(d,a)≥1/(2^k−1). This covers every row by a cylinder containing it, and the selected cylinders have summable reciprocal costs. Retain finitely many selected cylinders, but retain **their incident original rows**, with the original activation times. Move the finitely many primes of those cylinders into the core. Every such original row loses at least one prime factor from its outside part. Core precision stays bounded, since the formerly outside exponents were at most k. The retained system therefore has natural density equal to Haar by induction on k, also within the fixed original stratum (a finite union of strata for the enlarged core). The case k=0 has only finitely many moduli for bounded core precision.

For omitted rows, any delayed hit through X belonging to a covering cylinder of modulus d has d≤uₑ≤mₑ≤X. In the fixed stratum that cylinder contributes at most X/(Bd)+1 ≤ (1+B⁻¹)X/d. The tail of the summable cover is thus small in upper natural density and in Haar measure. Exhaust the selected cover and squeeze the densities, then average over the original core strata. No activation of an entire covering cylinder is needed.

## 3. Polynomial-root systems with bounded *distinct* outside support

Suppose each row label is a root modulo its row of at least one of finitely many fixed nonzero integer polynomials. Factor the polynomials over Q and let E be the largest multiplicity of a nonconstant irreducible factor. Enlarge a fixed exceptional prime set to include content, leading coefficients, discriminants of distinct irreducible factors, and their mutual resultants. A nonzero constant polynomial cannot contribute unbounded moduli and can be handled as a finite row set.

For a sufficiently large prime p outside the exceptional set, a hit with p^(E+1)|m forces n into a root class modulo p² of a simple distinct factor: at most one factor can vanish modulo p, and its power in the polynomial is ≤E. By Hensel there are O(1) such classes per p. As in the [polynomial root prime-edit criterion](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md), discard these rows at primes p>Y at upper natural cost at most
```
O(Σ_(p>Y) p^(−2)) + o(1) as X→∞,
```
since p≤X^(1/(E+1)) at an actual hit through X. The Haar cost is bounded by the same summable prime tail. Move the finitely many remaining exceptional or small primes into the core. At each such prime, deleting rows having core exponent at least j costs only the mass of finitely many polynomial-root neighborhoods modulo p^j, which tends to zero as j grows. These are fixed periodic sets; no uniform moving-modulus estimate is used. After these truncations, the distinct outside support bound k gives Ω≤kE and the preceding theorem applies. Let the finite-core exponent cutoff tend to infinity and then Y→∞.

The unrestricted step is unbounded Ω for unrelated labels. The proof uses a bounded number of addressed divisor charges per row both to control variance and to round the dual; dropping that condition would require a different estimate at both places.
