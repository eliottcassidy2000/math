# Smith factors of the all-order Frobenius ledger

The [all-order reconstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/95502cc2513dc17b4d70b41d4523cfcf8ceadf4f/research/heraclitus-cyclotomic-frobenius-band-cancellation.md) gives the integral map
`A_m: Z[T]/(T^m−1) → ∏_(d|m) Z[T]/Φ_d(T)`.
An index only counts the incompatible independently supplied reads in aggregate. The full Smith data say how much precision each obstruction needs:

    m=p^k: p^j occurs φ(p^(k−j)) times, for j=0,...,k;
    arbitrary m: if p^k || m, the p-primary cokernel is
       ⊕_(j=1)^k (Z/p^j) ^ ((m/p^k) φ(p^(k−j))).

In particular the full obstruction exponent is m; for p^k the largest precision obstruction occurs **once**, below a staircase of smaller obstructions.

## Unimodular elimination

Let q=p^(k−1). For 0≤r<q, choose c_r as the coefficient of T^(r+(p−1)q) and subtract it from the p−1 earlier coefficients in the same r-column, obtaining b_(r,t). This is an integral invertible basis change. The primitive remainder has coefficient vector b, since `T^(r+(p−1)q) ≡ −Σ_(t=0)^(p−2) T^(r+tq) mod Φ_(p^k)`. Meanwhile the coefficients at the lower-order carrier `T^q=1` are `p c_r+Σ_t b_(r,t)`. Send the sum of the b-columns through the lower-order readout and subtract it from the lower output components. This is an integral shear. The resulting map is exactly `I_φ(p^k) ⊕ p A_q`. The base `A_1` is the identity, so iteration gives the asserted Smith factors, not just their product.

For coprime a,b, the cyclic group ring for ab is the tensor product of those for a and b. On the target, `Z[ζ_d] ⊗ Z[ζ_e] ≅ Z[ζ_(de)]` when d|a and e|b: choose compatible roots, generating the latter ring by Bézout; the ranks agree. These identifications intertwine evaluation, up to a harmless root relabeling in each factor. Hence `A_(ab)` is a tensor product of the two readouts. At prime p each other prime-power factor becomes invertible, with its full source rank unchanged; there are m/p^k copies of the p-power calculation. Adjacent-level compatibility is thus a mixed integral precision ledger, not one Boolean mark or a norm inequality. Compare the determinant S-unit finite image obstruction only at the level of the common operation (computing an integral image); their carriers and maps are different.

This only diagnoses which synthetic integer divisors can glue to one cyclic Hecke coefficient ledger. It proves neither the occurrence of any such divisor nor geometric shtuka descent.
