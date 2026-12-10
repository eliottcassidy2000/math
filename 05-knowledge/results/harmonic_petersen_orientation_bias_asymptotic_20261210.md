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
