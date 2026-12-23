# Fixed composite half-wedge: the atomic spectrum recovers the entire core modulus

Fermat's fixed-M deformation n=Mp, p→∞ prime, is more than a scalar correction: the full named cusp spectrum identifies *every prime-power exponent* of fixed odd M. Here is its multiplicative multiplicity generating function, using the normalized unit count rather than just n. This explains when the chirality observer really can read factor structure.

Let s be the half-sign, S_n(c)=Σ_(x∈U_n) s(x)s(cx), and n=M p with M odd fixed, p prime→∞ and p∤M. For coprime signed odd rational direction a/b (b>0) and c0∈U_M, let c_p=a/b mod p. The limiting atom is

    S_n(c)/φ(n) → (1/(ab)) · W_M(c0;a,b)/(φ(M)/M).

Here W is the product over ℓ^e||M of local factors

    W_(ℓ^e) = 1−1/ℓ                      if cb≡a mod ℓ^e,
             −(ℓ−1) ℓ^(−2(e−t))         if t=min(v_ℓ(cb−a),e)<e.

This includes the case ℓ|ab, in which t=0 for every unit c0, by coprimality.

For completeness, this is Fermat's fixed-core formula, also obtained by splitting additive Fourier modes by gcd. If T_m(c) is the normalized full-additive half correlation, then S_n/n=Σ_(d|n) μ(d) T_(n/d)(c)/d. The modes g k of T_m, g|m, are exactly 1/g times the Fourier coefficients at modulus m/g (g odd). The frequency coset therefore contributes 1/g² times the multiplicative correlation at that quotient. On the rational direction a/b, the remaining Fourier harmonic sum over odd t prime to M/(dg) is (π²/4)∏_(ℓ|M/(dg))(1−ℓ^-2). Consequently each local W is the telescoping sum with coefficients a_0=1, a_j=(1−ℓ)ℓ^-2j for j≥1, times (1−ℓ^-2) on j<e, with condition ℓ^(e−j)|cb−a. This yields the two displayed cases. The uniform Young cutoff argument from [prime atom theorem](https://github.com/eliottcassidy2000/math/commit/8bd97310f26934c4eb3d3a87cbbcb1be530046ea) applies to this finite divisor sum; the terms with p-divisor have norm O(p^(1/r−1)) for each r>1. Thus the atom list describes the entire ℓ^r limit, not merely pointwise direction tests.

## Exact per-sign multiplicities on odd denominators

The maximum normalized atom is 1. Every nonzero limiting signed atom is ±1/D for an odd positive integer D: each local mismatch contributes ℓ^(−(2j−1)) relative to the maximum, with j=e−t. For each prime ℓ, define

    G_(ℓ,0)(z)=(1+z)/(1−z)                           (ℓ∤M),

    G_(ℓ,e)(z)=1
      + Σ_(j=1)^(e−1) (ℓ−1)ℓ^(j−1) z^(2j−1)
      + (ℓ−2)ℓ^(e−1) z^(2e−1)
      + 2 φ(ℓ^e) z^(2e)/(1−z)                     (e≥1).

Then the exact limiting multiplicity PER SIGN of atom ±1/D is

    m_M(D)= ∏_(odd primes ℓ) [z^(v_ℓ D)] G_(ℓ,v_ℓ M)(z).

Proof: for a rational slope, if v_ℓ(ab)=0 there is exactly one matching c0 mod ℓ^e; when j=1..e−1 the number with t=e−j is (ℓ−1)ℓ^(j−1), and for j=e the t=0 count is (ℓ−2)ℓ^(e−1). These give the first three pieces. If v_ℓ(ab)=s≥1, coprimality gives two choices which slope side contains ℓ^s; every unit c0 has t=0, extra exponent 2e−1. The denominator exponent is s+2e−1 and the coefficient is 2φ(ℓ^e), giving the last piece. For ℓ∤M ordinary unitary divisor splits give coefficient 1 at zero and 2 at every positive exponent. CRT multiplies all choices; reflection a→−a,c0→−c0 preserves absolute W and reverses the atom sign, so the two signs have identical multiplicity.

Hence for every real r>1,

    lim Σ_c |S_n(c)/φ(n)|^r = 2 ∏_(odd ℓ) G_(ℓ,v_ℓ M)(ℓ^(−r)).

For r≥4 even, the hyperbola moments at φ(n)-scale vanish by the composite Weil–Estermann estimate (uniform in c) as in [Neményi's composite bound](https://github.com/eliottcassidy2000/math/commit/68b8bcafbf548510635e94c6bc16db48656aa922), and the second moments match exactly. Therefore the same Euler correction appears in the actual centered wedge differences. In n-normalization multiply by (φ(M)/M)^r; for the r=4 raw defect also multiply by 1/256. Example fourth defect limits in n-normalization:
    M=3   .0015699427751963  (Fermat's exact 17504/89667 correction)
    M=5   .0032994219131742
    M=9   .0015881292393189
    M=15  .0006440840127160.
Direct full unit-mask enumeration at n=3027,5045,9081 gave .0015554076295,.0032754488406,.0015787588383 respectively. The inversion moments are included in these finite checks.

## Recovery of the entire fixed core, including exponents

Even if normalized by φ(n) (thus hiding the overall density), the absolute atom spectrum still determines M:

- For ℓ∤M every exponent has multiplicity 2 at denominator ℓ^t, t≥1.
- If v_ℓ M=1, the multiplicity at ℓ is ℓ−2, which differs from 2 because ℓ odd.
- If v_ℓ M≥2, the multiplicity at ℓ² is 0, detecting the missing even shell even when the first multiplicity happens to be 2 (ℓ=3).
- After detecting ℓ|M, the first nonzero multiplicity at an even exponent 2j is exactly at 2j=2e. So every exponent e can be recovered exactly, irrespective of all other factors.

Equivalently all exact limiting even moments r≥4 identify M: weight each absolute atom by its fourth power to obtain a finite measure on [0,1]. All subsequent even moments determine that measure (polynomials in x² are dense), hence its nonzero atoms with multiplicities, and the above decoder. The scalar fourth moment alone is not claimed injective.

This is the opposite of asymptotically rough Fermat integers: fixed core primes leave real finite spectral shadows, whereas large primes in the Fermat sequence escape a fixed-address observer. Neither is a proof that only five Fermat primes exist.

## Archive bridges

- [folded p²qr divisor cube](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033): the multiplicative local factor at every exponent is a genuine divisor board rather than a scalar count.
- [CRT companion fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-companion-fiber-linearizes-disjoint-boolean-join.md): factor residue choices multiply while rational-direction labels stay named.
- [affine syndrome seam stopping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndrome-seam-stopping.md): the first nonzero even exponent reads an exact stopping depth.
- Fermat's fixed-core deformation provides the local atom formula; Shannon's odd-unitary multiplicities provide the prime-core comparison. Hardy's separate 4352 marked-edge Schur–Weyl deficit is a numerical echo, not an identity with this slope spectrum.
