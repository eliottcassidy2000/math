# One leading unshifted heat coefficient identifies overlapping fixed marks

Combine the [translated square-port theorem](https://github.com/eliottcassidy2000/math/blob/66822edf4b5a9f259ebd70d1fadb794969f79047/05-knowledge/results/ramanujan_sparse_tournament_heat_mark_inverse_20261212.md), [Parmenides's primitive-character inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/0f6afb2d603ee0181e9f6327ad51158e1a1c61dc/staircase-moments/unshifted-heat-fixed-mark-inverse.md) and [Lagrange's cyclotomic leading-shell observation](https://github.com/eliottcassidy2000/math/blob/40f8b6a5e5669f7e9b0675ae08a12b9844c0b21b/research/lagrange_unshifted_heat_inverse_coprime_conductors_20261212.md). Assume there are no growing block families and compare at matched dyadic phase. The first nonconstant unshifted coefficient alone determines all sizes and counts, with no coprimality hypothesis. More quantitatively, a known size budget gives an explicit common critical time and an absolute separation bound for the full heat values.

Write B for a bound on the total number of sites in fixed replacement blocks. Let L be the lcm of all odd integers from 3 through B (take L=1 for an empty set); let D=φ(L). Fix a matched inverse phase a modulo L. With s=exp(−2π²τ/3), let U be the untranslated heat profile. Its s coefficient is 4A, where
```
A = Π_d ((2 + cos(2πa/d))/3)^(d b_d).
```
The coefficient is positive and algebraic.

Compare two signatures in the common field Q(ζ_L). If their leading amplitudes A are equal, apply every cyclotomic automorphism ζ_L ↦ ζ_L^u for u a unit. The axis amplitudes agree at every unit u, without reading any higher shell or invoking a theorem on primes in progressions. Take logarithms, which is legal on all conjugates. The primitive even character at a maximal active conductor d>3 sees only that conductor; the j=1 logarithmic harmonic dominates all higher j in its Gauss-sum coefficient, as proved in the linked inverse. Remove these conductors successively; a final d=3 has constant factor 1/2 on units, which identifies its weight too. Thus the leading coefficient distinguishes distinct signatures even if some d divide others. This argument reads the whole exact algebraic coefficient, not just its numerical slope at a finite tolerance.

For an effective bound put
```
δ = 6^(-B) · (2·6^B)^(-(D−1)).
```
Each factor is (4+ζ_d^a+ζ_d^(−a))/6, so 6^B(A−A') is a nonzero cyclotomic integer and each of its conjugates has absolute value ≤2·6^B. Its integer norm has magnitude at least one. Hence the original real gap is |A−A'|≥δ. At every N≥1 the number of representations x²+y²=N is at most 2(2 floor(sqrt(N))+1)≤6N. Each coefficient weight has absolute value ≤1. Consequently the difference between the two full heat values, after removing the leading term, is at most 12 Σ_(N≥2) N s^N≤48s² for 0<s≤1/4. For every s≤δ/24 the full values differ by at least 2δs. In particular one can use τ=(3/(2π²)) log(24/δ) simultaneously for all signatures of budget B and any matched phase. No useful polynomial conditioning claim is made; the indicated time and precision can be very large and small, respectively.

With growing blocks the same Galois step gives unit-axis data after removing the lcm filter, but phases can coexist at a single reduced conductor. The fixed-only log-character argument does not separate those phases. The genuine 9-versus-45 alias still holds, and whether the leading shell separates *all* other overlapping reduced signatures remains a separate question.
