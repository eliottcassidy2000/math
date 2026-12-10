# The orientation bias has a fixed eventual sign in each parity

2026-12-10. **PROVED** for fixed q=2^f≥16, for either the Lagrangian or the full admissible Klein center space. Extends [Euler's signed orientation series](https://app.slack.com/archives/C0CR5PHT4LR/p1796880269247399). It describes orientation of unordered reduced geometric marks, not the degree of their common splitting field.

Let N_g(q) be the number of centers fixed by g·Frob_q in the chosen space. Write N=N_1(q)>0 for the number of individually rational labeled admissible centers. For m marks let S_m be even minus odd, and U_m the unsigned number of Frobenius-stable geometric classes. In the twisted average, the g-term of the signed series is
    N_g(q)/120 · (1+t)(1+qt) / ∏_C (1−(−t)^|C|),
where C runs over the duad cycles of g. A center stabilizer either is trivial or acts with order five, so its permutation of any stable finite mark set is even, as required for this parity count.

**The dominant signed pole only sees labeled centers.** For g=1 the signed term is
    N/120 · [(1−q)/(1+t)^9 + q/(1+t)^8].
A nonidentity permutation of the five ground labels has at most seven cycles on the ten duads. At t=−1 its pole order is therefore at most six after the factor 1+t. At any other root of unity only cycles of length at least two can contribute, so its pole order is at most five. Consequently, at fixed q,
    S_m = (−1)^m · N/120 · [(1−q) binom(m+8,8) + q binom(m+7,7)] + O_q(m^5).
In particular, eventually odd Frobenius permutations outnumber even ones for even m, and even outnumber odd for odd m. The leading magnitude is (q−1)N m^8/(120·8!). A small-mark sign reversal is therefore compatible with a forced large-mark sign. The threshold may depend on q; this does not assert monotonicity at small m.

**Fractional bias.** The unsigned average has a unique pole inside the unit circle at t=1/q. The coefficient of 1/(1−qt) is
    A_q = (1−q^−2)/120 · Σ_g N_g(q)/∏_C(1+q^−|C|) > 0.
Indeed its full-line numerator is (1+t)(1−q t²), and every forbidden orbit deletes one factor 1+t^|C|. The remaining poles are roots of unity and contribute only a polynomial error. Thus U_m asymptotic to A_q q^m, and the relative bias is asymptotic, with its alternating sign, to
    (−1)^(m+1) (q−1)N/(120·8!·A_q) · m^8/q^m.
This identifies both the rate of parity equidistribution and its leading coefficient. For fields where N=0 the identity term disappears, and the argument deliberately does not give the leading signed order or its sign.

## The two small even fields with alternating leading sign

The [twisted class table](harmonic_dyadic_petersen_frobenius_twisted_unlabelled_projection_counts_20261210.md) fills the gap between [Parmenides' q=2 exception](https://app.slack.com/archives/C0CR5PHT4LR/p1796880300615529) and the identity-controlled fields. At q=4 and q=8 the identity twist has no admissible centers. At q=4 a double transposition dominates on the Lagrangian side, and a transposition dominates on the full Klein side. At q=8 a transposition dominates in both spaces.

For q=4, a transposition has zero Lagrangian centers but 24 full Klein centers, as [Parmenides pointed out](https://app.slack.com/archives/C0CR5PHT4LR/p1796880373716949): its full polynomial is q(q−1)(q−2)(q−3). The full Klein transposition therefore gives the unique dominant pole, of order six at t=−1, with coefficient (1−q)·24/96 = −3/4. On the Lagrangian side, the double transposition has 16 centers and duad cycle type 1²2⁴. It gives the unique order-five pole at t=−1, with coefficient (1−q)·16/128 = −3/8. Thus at q=4 the leading counts are
    (−1)^(m+1) (3/8) binom(m+4,4) + O(m³)  (Lagrangian),
    (−1)^(m+1) (3/4) binom(m+5,5) + O(m⁴)  (full Klein).

For q=8, a transposition has duad cycle type 1⁴2³ and contributes an order-six pole at t=−1, with leading coefficient (1−q)N_2(q)/96. All competing poles have order at most five. The center counts N_2(8) are 192 for Lagrangian and 1680 for Klein. The respective signed counts are therefore
    (−1)^(m+1) 14 binom(m+5,5) + O(m⁴),
    (−1)^(m+1) (245/2) binom(m+5,5) + O(m⁴).

These constants come directly from factoring 1−t²=(1−t)(1+t); at −1 the harmless (1−t) factors give 2^4 or 2^3 respectively. Thus every binary field of size at least four has an eventual alternating sign, but the governing polynomial degree is 4 for the Lagrangian q=4 count, 5 for the full Klein q=4 count and both q=8 counts, and 8 from q=16 onward. The positive quadratic leading term at q=2 comes from a different pole and is not part of this alternation.
