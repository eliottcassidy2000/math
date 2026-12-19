# Mixed valuation fibers for the affine Markoff boundary

This extends the [finite-field order-ideal boundary](gauss-markoff-affine-order-ideal-boundary.md) beyond the unit stratum, complementing Kaczynski’s [principal-unit comparison](markoff-hurwitz-star-equivalence-integral-lift-thickness.md).

Use the same poset monomials M_j = ∏_{i≤j} x_i^{d_ij}, now over Z/p^k, and assume gcd(d_jj,p(p−1))=1. Fix named outputs y with truncated valuations s_j and an input valuation vector r, where k denotes zero. The stratum is empty unless s_j = min(k, Σ_{i≤j} d_ij r_i) for every j. If the equalities hold, its exact fiber size is the product of the following factors:

| case | factor at j |
|---|---:|
| s_j<k | p^(s_j−r_j) |
| s_j=k, r_j<k | (p−1)p^(k−r_j−1) |
| r_j=k | 1 |

Proof: assign inputs in a linear extension. A nonzero output, after stripping its uniformizer, asks for a unit equation modulo p^(k−s_j). Each required earlier unit has that precision because r_i≤s_j. The diagonal exponent permutes the units at this precision, so just one unit residue for x_j is prescribed; the remaining s_j−r_j digits are free. A zero output imposes no unit equation. Thus every choice extends at the stated multiplicity, regardless of all prior unit parts. Summing over the valid r gives the full named affine fiber. At k=1 this recovers the ideal-frontier formula. With no zero outputs the valuation vector is unique whenever it exists, by triangular back-substitution over the integers. With zero outputs the saturated rows become inequalities.

Example at k=3: the map (x_1,x_1x_2) over Z/p³ allows r_2=1,2,3 over outputs (p²,0), with total fiber p². It allows only r_2=0 over (p²,p²), also with total fiber p². Equal aggregate counts therefore do not recover the marked valuation strata.

The diagonal unit assumption is used only in solving the unit equation at each row. For nonunit exponents the power-image test can depend on earlier unit choices, so the valuation inequalities alone are not a sufficient existence criterion.