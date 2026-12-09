# A common-level mixed Hecke insertion for the cubic theta channel

**Proved.** The three cubic determinant twists can be transported through one actual ordinary theta operator at a fixed relative level. A single mixed Hecke insertion then gives exactly the cubic split selector on a common source, with no archimedean norm cost beyond the original theta operator. The level condition at the ramified places is uniformly controlled by the scalar ideal \(12\mathcal O_E\), independent of the dyadic tower. This is a one-insertion transfer, **not** the size and divisibility estimate on a growing chain.

This builds on the [elliptic residue block](ELLIPTIC-THETA-BLOCK.md), the [dyadic host and local character](DYADIC-HOST-HECKE.md), and the independent [level-108 ray-class computation](../grh_overnight_level108_theta_mellin_20261209/README.md). The latter identifies the cubic character's exact conductor \((6)\) on \(F=\mathbf Q(\sqrt{-3})\). The host parameters are from [PrimeSums.lean](https://raw.githubusercontent.com/lsernau/grh-lean/main/grh/src/New/Reduction/PrimeSums.lean). The distinction between a torsor-marked map and an unmarked module also occurs in the repo's [finite-Artin norm flow](../gestalten_absolute_artin_shtuka_first_sector_20261208.md).

## 1. Relative level at the two ramified rational primes

Let \(\psi_E=\psi\circ N_{E/F}\), and \(\xi=\widetilde\psi_E\circ\det\) on a unitary group over \(E^+\). At a place \(w\) over \(\mathfrak p\) of \(F\), an element \(x\equiv1\bmod 6\mathcal O_{E,w}\) has \(N_{E_w/F_\mathfrak p}(x)\equiv1\bmod6\mathcal O_{F,\mathfrak p}\): choose an integral basis of the finite free DVR extension and take the determinant of a matrix congruent to identity. This argument works through wild ramification, not just on a fixed ramification degree. Thus \(\psi_E\) kills \(1+6\mathcal O_{E,w}\) at the places above 2 and 3. At any place away from 2 and 3 it kills unit groups.

To descend on the norm-one torus at a bad place, suppose \(u\bar u=1\) and \(u\equiv1\bmod 12\mathcal O_{E,w}\), on both sheets at a split place. Use the explicit Hilbert–90 representative \(x=(1+u)/2\), which is a unit congruent to \(1\bmod6\) and satisfies \(x/\bar x=u\). It follows that \(\widetilde\psi_E(u)=1\). Since the determinant preserves this principal congruence, the scalar level \(12\mathcal O_E\) suffices for \(\xi\); away from those two primes the usual integral levels already lie in its kernel. This is a relative level statement: local valuations of the ideal \(12\) may grow with ramification, but no new rational primes or larger scalar modulus are required.

For **any** original compact level \(K\) in such a stage, \(K^\circ=K\cap\ker\xi\) has index at most three in \(K\), globally, not one factor per ramified place. All three \(\xi\)-twisted copies of the original \(K\)-level functions occur at this common refinement. The phases are roots of unity and are trivial at infinity, so multiplication by them is an archimedean isometry and preserves pointwise algebraic integrality in the coefficient ring. This does not claim that every specialized congruence lattice selected for the original proof has an unchanged covolume after changing level.

## 2. A marked compression of one ordinary theta operator

Let \(\Theta:\mathcal H_{\rm in}\to\mathcal H_{\rm out}\) be one of the ordinary theta maps, restricted to spaces where it is defined; for the norm bound below take finite-dimensional definite levels or another bounded restriction. Multiplication by the determinant character on the input and output gives isometries \(U_{j,\rm in},U_{j,\rm out}\), \(j=0,1,2\), onto their transported spaces. The transported theta maps are
\[
 \Theta_j=U_{j,\rm out}\Theta U_{j,\rm in}^{-1}.
\]
On the integral-kernel presentation this is literally multiplication of the kernel by \(\xi_{\rm out}(h)^j\overline{\xi_{\rm in}(g)^j}\), not an assumed desingularization of the original short-form lattice. The usual [unitary splitting rule](https://doi.org/10.1007/BF02773003) is the corresponding source of determinant phases in Weil kernels. The argument here only uses the gauge formula, so it does not require a new global Rallis identity.

Let \(H_w\) be a spherical Hecke operator at one of the active split places from the [host note](DYADIC-HOST-HECKE.md), with basic coset represented by \(h=\operatorname{diag}(\varpi_v,1,\ldots,1)\). Normalize its convolution measure to mass one. If \(g_w=\psi_E(\varpi_w)\), right convolution gives \(H_wU_{j,\rm out}=g_w^jU_{j,\rm out}H_w\), after choosing the right-action convention (the inverse convention makes no difference in the summed identity). Indeed \(\xi\) has the same value throughout the double coset. Therefore the following common-source mixed compression is an **exact operator identity**:
\[
 \begin{aligned}
  j=0,1,2:\quad
  U_{j,\rm in}^{-1}\Theta_j^*H_w\Theta_jU_{j,\rm in}
     &=g_w^j\,\Theta^*H_w\Theta,\\
 \frac13\sum_{j=0}^2 U_{j,\rm in}^{-1}\Theta_j^*H_w\Theta_jU_{j,\rm in}
     &=\mathbf1_{\{g_w=1\}}\ \Theta^*H_w\Theta .
 \end{aligned}
 \tag{1}
\]
If a Hermitian form is wanted use the real part of the summed operator (or the paired adjoint at the other sheet). The identity survives the adjoint. As each right translation is unitary for the full automorphic inner product, \(H_w\) has operator norm \(\le1\), so the mixed compression in (1) has norm at most \(\|\Theta\|^2\). Leaving out the insertion \(H_w\) makes each of the three expressions identical and erases the label, exactly as in the [cubic ordinary Gram obstruction](ELLIPTIC-THETA-BLOCK.md).

There is also a clean local denominator check. At a split \(\mathrm{GL}_n\) place of residue size \(q\), the basic coset has \(v_n(q)=1+q+\cdots+q^{n-1}\) right cosets; the cosets are the index-\(q\) sublattices between \(\varpi\mathcal O_v^n\) and \(\mathcal O_v^n\), hence the hyperplanes of the residue space. Normalization by \(v_n(q)\) is a \(p\)-adic unit at its **own** marked rational \(p\), as is \(1/3\) at \(p\ne3\). It is not an everywhere-integral normalization: other primes dividing the index and archimedean height must be charged if one attempts to use products of such averages.

## 3. The one-time character separation budget and the remaining gap

On an integral \(\mathcal O_F\)-lattice \(M\) with the cyclic group action, let \(M_j\) be its three true eigenlattices. The Fourier idempotents are orthogonal for an invariant Hermitian metric and have norm at most one. Since \(3e_j(M)\subset M_j\),
\[
 3M\subseteq M_0+M_1+M_2\subseteq M .
\]
Thus one simultaneous separation needs only a quotient killed by the rational prime \(3\), and the length over \(\mathcal O_{F,\lambda}\) is at most twice the rank (because \(v_\lambda(3)=2\)). There is no need to divide three times on each layer of a commuting chain; one may carry the whole rank-two augmentation, or do the separation only at the end. This abstract budget does not assert that the original theta maps preserve the particular combined lattice required by a new determinant proof.

The genuine new information in (1) is the class-dependent **relative** compression, with a bounded norm and a fixed local coefficient extension. Moving it through a long chain without charging fresh level/discriminant/Hecke costs, and getting the new class-dependent prime divisibility in the **same** globally short forms, is unresolved. In particular the three maps \(\Theta_j\) without the insertion have the same covolumes and elementary divisors as \(\Theta\) in transported gauges; their mere existence is not an advance on the prime inequality. The [dyadic product obstruction](DYADIC-GATE-DEBT.md) gives an unconditional cost even if every coincidental marked-prime factor of an independent product is credited.
