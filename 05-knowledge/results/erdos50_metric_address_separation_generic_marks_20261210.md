# Generic real marks retain the quantitative totient collision law

**PROVED**, for Lebesgue-almost every fixed tuple of real marks. The [grouped real-mark collision formula](erdos50_totient_fractional_collision_all_real_orders_20261210.md) separates exact coincidences from distinct addresses, but exact injectivity alone gives no quantitative separation. A metric height bound supplies that missing readout and preserves the [first norm-dependent correction](erdos50_collision_first_metric_correction_20261210.md) for generic real marks. Separately, all nonzero real **algebraic** marks give exact address injectivity by Baker's theorem; the qualitative algebraic statement by itself does not supply the quantitative conclusion.

Fix a deterministic assignment \(\tau(p)\in\{1,\ldots,m\}\) of primes to finitely many types, and vectors \(v=(v_1,\ldots,v_m)\in(\mathbb R^d)^m\). For a finitely supported signed address \(c=(c_p)\) with \(c_p\in\{-1,0,1\}\), write
\[
 H(c)=\prod_{c_p\ne0}p,\qquad
 L_c(v)=\sum_p c_p\log\!\bigl(p/(p-1)\bigr)v_{\tau(p)}.
\]
For Lebesgue-almost every \(v\), for each \(A>1+1/d\) there is \(c(v,A)>0\) such that **every nonzero** signed address satisfies
\[
 \|L_c(v)\|\ge c(v,A)\,H(c)^{-A}.
 \tag{1}
\]
This holds for a fixed type assignment without asking it to be periodic. Any norm gives the same conclusion up to constants. For residue marks with a fixed modulus, including additional types for its exceptional primes, (1) gives the same quantitative off-prefix collision estimate, all fixed real moment asymptotics, and the first metric-dependent correction proved in the rational case.

## Metric height separation

Group \(L_c\) by types, with real coefficients \(s_j(c)=\sum_{\tau(p)=j}c_p\log(p/(p-1))\). Any nonempty group has nonzero coefficient by taking the rational product and its valuation at the largest prime in that group. Before reduction its numerator and denominator are at most \(H(c)\), because every factor is either \(p/(p-1)\) or its reciprocal, once. The mean-value theorem for integer logarithms therefore gives \(|s_j(c)|\ge H(c)^{-1}\) for at least one group.

Work first on a fixed bounded box of mark parameters, and keep all vectors but such a \(v_j\) fixed. The Lebesgue measure of the set \(\|L_c(v)\|\le H(c)^{-A}\) in the box is \(O(H(c)^{-d(A-1)})\), since in the \(v_j\) coordinates alone it confines a \(d\)-dimensional ball to radius \(O(H(c)^{1-A})\). At height \(H(c)=n\) the number of sign choices is at most \(2^{\omega(n)}\) on the unique possible squarefree support. Summing \(2^{\omega(n)}\le\tau(n)\) gives \(O(R\log(2R))\) total addresses through height \(R\), by the harmonic estimate for the divisor summatory function. On dyadic shells the bad-mark measure is thus summable whenever \(d(A-1)>1\). Borel–Cantelli gives the bound for all large heights. Every finite exact vanishing condition has measure zero by the same coefficient argument, so the finitely many small-height exceptions can be absorbed in the positive constant. Enlarge the box and take a countable set of exponents decreasing to \(1+1/d\), obtaining the single full-measure set claimed for all larger exponents.

## Consequences for the collision estimates

Use the [off-prefix proof](erdos50_all_fractional_collision_moments_20261210.md). Its last-occupied-block estimate needs only a fixed finite nonzero family of directions, not rationality. At small primes \(p\le Q=\ell^D\) the same exponential-moment bound shows that the total logarithmic active height is at most \(c_0\ell\) except with probability \(\exp(-\Omega(\ell/\log\ell))\). If the prefix differs, at least one coordinate of the replica *tuple of differences* is a marked difference of two copies, with coefficients \(0,\pm1\). By (1) its norm is \(\gg e^{-A c_0\ell}\). Choose \(c_0<1/(4A)\); this is the same usable prefix gap as before. The tail bound and the entire proof of arbitrary inverse-logarithmic suppression of off-prefix collisions now go through unchanged. The [first correction proof](erdos50_collision_first_metric_correction_20261210.md) only uses that suppression and the finite residue marking in its transition band, giving both its real-order and integer-product-norm conclusions for these generic marks.

A useful deterministic sufficient replacement for (1) is any lower bound \(\|L_c(v)\|\ge\exp(-C(1+\log H(c))^\kappa)\), with fixed \(C,\kappa>0\). Choose the small-prime logarithmic height budget to be \(c_0\ell^{1/\max(1,\kappa)}\) rather than \(c_0\ell\). Its exceptional probability remains smaller than any log power by the same exponential moment, and the gap is still at least \(h^{1/4}\) after adjusting constants. Exact address injectivity alone gives no such height budget.

## Algebraic marks: no grouping needed at leading order

For any finite list of primes their real logarithms \(\log(p/(p-1))\) are rationally independent: clear a hypothetical rational relation to integers, exponentiate, and use the largest prime valuation. They and \(2\pi i\) are also rationally independent. [Baker's linear independence theorem](https://doi.org/10.1112/S0025579300003971) therefore makes these real logarithms linearly independent over the algebraic numbers. With fixed nonzero real algebraic vector marks, any nonzero signed address has an ambient coordinate giving a nontrivial algebraic linear form in those logarithms. It cannot vanish. Thus no grouping is needed in the arbitrary-real leading collision formula for algebraic marks, of any rational rank. This qualitative proof does not apply to the transcendental two-mark examples where distinct addresses really coincide.

**Next test:** obtain a suitable dependence on the variable rational heights in a fixed-length algebraic-coefficient logarithmic form to give deterministic quantitative corrections for algebraic marks. None of these separation statements estimates the \(O(h)\) ball mass needed for a finite positive derivative.
