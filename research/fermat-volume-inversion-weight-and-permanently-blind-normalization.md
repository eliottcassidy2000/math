# Inversion-symmetric normalization makes the branch bit permanently invisible

The [all-lag Fermat-volume law](https://github.com/eliottcassidy2000/math/blob/bd42650dbc1dcdd8b7dea0ab370e53b49a5eeb0c/research/berggren-all-fermat-factors-volume-lag-inversion-exact-depth.md) comes from a more general local comparison. It identifies exactly which orientation mark the inverted partner needs, and when *no number of delayed reads* will recover it.

At an odd prime \(p\), take nonnegative integers \(A,B\), positive \(d\) with \(p\nmid d\), and study
\[
U(m)=m^A(m+1)^B(m-1)^{2d}
\]
on \(v_p(m-1)=e\ge1\). Compare the two branches of the same exact \(U\) with normalized residues \(u=(m-1)/p^e\) and \(-u\) mod \(p\). They exist uniquely on their specified residue balls: \(U/p^{2de}\) has reduction \(2^B u^{2d}\) with unit derivative. There can be other branches if \(2d\) has further roots of unity mod \(p\); this result concerns the named antipodal pair.

Set \(\nu=2A+B+2d\). Inversion now gives exactly \(U(1/m)=m^{-\nu}U(m)\). For any integer power return \(r>1\), the two delayed readings \(U(m^r)\) differ, after division by \(p^{2de}\), at valuation
\[
2d\,v_p(r)+e+v_p(\nu)+v_p(r-1).
\]
Divide instead by the full stable magnitude \(p^{2d(e+v_p(r))}\) in the delayed chart to get valuation \(e+v_p(\nu)+v_p(r-1)\). This includes returns with \(p\mid r\), which really do erase an additional \(2d\,v_p(r)\) digits in the old frame.

Indeed \(m^{-1}\) differs from the true companion by valuation \(2e+v_p(\nu)\), by the unit-derivative argument and LTE. Define the ratio \(R(m)=U(m^r)/(r^{2d}U(m))\). It is a unit, and its inverse partner satisfies \(R(1/m)=m^{-\nu(r-1)}R(m)\). The latter difference has the claimed valuation without \(2d\,v_p(r)\). It cannot be cancelled by the correction from \(m^{-1}\) to the true companion: \(R\) gains \(v_p(r-1)\) in its Lipschitz bound. When \(r\) is a unit, use the factorization in the earlier note, taking the appropriate powers of the three factors. When \(p\mid r\), \(v_p(r-1)=0\), and the only new factor is \(g_r(m)/r\), \(g_r=(m^r-1)/(m-1)\). Its binomial series has constant one after dividing by \(r\). The varying terms are integral Lipschitz on \(1+p^e\mathbf Z_p\), since their differences gain at least \((j-2)e-v_p(j)\ge0\) for \(j\ge2\). This handles all \(r>1\).

Finally use the canonical near-one square root and replace the read by \(\widetilde U(m)=m^{-\nu/2}U(m)\). Then \(\widetilde U(m^{-1})=\widetilde U(m)\) exactly. But inversion commutes with *every* power return. Therefore the complete infinite set of normalized delayed readings is identical for these two genuinely distinct parents. It is not a precision problem; the mark has been removed by the normalization itself. The unnormalized Berggren half-edge volume has \(\nu=5\), explaining both the exceptional extra fifth-place digit and why the corresponding symmetric statistic cannot be repaired by waiting. This is a marked local transport result, not a global rational orientation test.
