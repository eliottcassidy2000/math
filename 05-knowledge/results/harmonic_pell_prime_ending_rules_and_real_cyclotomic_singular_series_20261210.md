# The exact decimal endings on every non-twin Pell rail

December 10, 2026. [The golden rail's wheel](https://github.com/eliottcassidy2000/math/commit/68aa7eacec4a98a4190a5208c9e403e391bd7f05) admits only endings 1 and 9. The [prime-step Pell inverse](triangular_semiprime_gap_exact_pell_step_and_prime_residues_20261210.md) gives an exact extension to every deeper rail. There is also one all-step singular-series factorization, naturally using the same dyadic Frobenius order that controls [the integral overlap](pell_prime_sandwich_cyclotomic_norms_and_dyadic_overlap_20261210.md).

For odd Y≥3 and prime step ℓ=2r+1 let p=S_(r+1)(Y)−S_r(Y), q=S_(r+1)(Y)+S_r(Y), where S_0=0,S_1=1,S_(i+1)=2Y S_i−S_(i−1). Assume both values are prime. The following conclusions are unconditional:
* For all steps, p≡1 mod 4 and q≡ℓ mod 4.
* For ℓ>5, a digit 3 or 7 occurs **if and only if** ℓ≡±2 mod 5 and Y≡±1 mod 5. It occurs in at most one of the two primes. At Y≡1 the larger prime carries it; at Y≡−1 the smaller one carries it.
* Thus at any such step with ℓ≡±2 mod 5, exactly 2/5 of the finite-wheel candidate weight has one prime ending in 3 or 7. The hexagonal filter does not change that figure. This is not a claim of unconditional equality of prime counts.
* In the entire nontwin family with product ≤X there are only O(X^(1/6)/(log X)²) pairs with either ending 3 or 7: they all lie beyond the golden rail, so the [deeper-rail sieve](harmonic_planar_pell_prime_sandwich_dimension_two_sieve_20261210.md) applies. No relative-frequency asymptotic follows without a prime-pair lower bound.

## The marked endpoint residues

For odd Y the recurrence modulo 4 is just S_i≡i, giving the first statement. More precisely S_i is a polynomial in Y² for odd i and Y times such a polynomial for even i. Evaluating at 1 and using Y²≡1 mod 8 gives S_i≡i or iY mod 8 respectively. Consequently p,q mod 8 are also read directly from r and Y mod 4; that includes the different triangular and hexagonal orientations at ℓ=5.

Modulo 5, at Y=1 the pair is (1,ℓ), and at Y=−1 it is ((−1)^rℓ,(−1)^r). At Y=0 the recurrence alternates zero and ±1, so both output values are ±1. The two other values Y=±2 give coefficients 2Y=±1 up to sign. The coefficient-one recurrence has period six with values 0,1,1,0,−1,−1, and the negative-coefficient recurrence differs just by alternate signs. At consecutive indices r,r+1 exactly one term is zero unless r≡1 mod 3. The latter would imply ℓ=3, not a deeper step. So the output pair again has both values ±1. This proves the complete digit criterion. At ℓ=7 the five Y-classes 0,…,4 give ordered endings (1,9),(1,7),(1,1),(9,9),(3,9), all with equal wheel weight. Multiplying the endpoints' odd residues recovers the compound base's ending without introducing a new choice.

## The common singular-series factorization

Let K_ℓ=Q(ζ_ℓ)^+ have degree r, let κ_ℓ be the residue of its Dedekind zeta at one, and for p≠ℓ let f_p be the order of p in (Z/ℓ)^×/{±1}. With ν(p) the count of forbidden Y residues, the local series for simultaneous primes can be written as
    S_ℓ = κ_ℓ^(−2)
          · (1−2/ℓ)/(1−1/ℓ)²
          · ∏_(p≠ℓ) (1−ν(p)/p)/(1−p^(−f_p))^(2r/f_p).
The displayed product is absolutely convergent and positive. This is an identity of singular-series constants, not Bateman–Horn itself. To see it, the even characters modulo ℓ, including the trivial one at unramified primes, give the local determinant
    ∏_(χ even)(1−χ(p)/p) = (1−p^(−f_p))^(r/f_p).
The nontrivial even L-values at one multiply to κ_ℓ by the abelian factorization of the zeta function. Pointwise divide the ordinary local factor (1−ν(p)/p)/(1−1/p)² by the corresponding squared nontrivial-character determinant. This gives the displayed local correction, with the ramified prime treated separately. The ordinary-order Euler products at one are justified by the [Mertens theorem in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), since the sum of each nontrivial character on the residue classes is zero. For f_p=1 and odd p≠ℓ the linear terms cancel because ν(p)=2r, while for f_p≥2 they are both already absent. At ℓ the forbidden classes are t=±2; at 2 there are none. If Y is restricted to a fixed odd triangular or hexagonal residue class modulo 4, the odd-prime factors are unchanged and the prime-two factor is still the same.

In particular the dyadic correction is (1−2^(−f_2))^(−2r/f_2). The integer f_2 is also the degree of each field factor in the dyadic overlap of the opposite norm polynomials. For ℓ=5 this recovers 16/9 at two; for ℓ=7 it is 64/49. Thus the decimal wheel, the local intersection, and the Euler product are separate readouts of the same cyclotomic pair.
