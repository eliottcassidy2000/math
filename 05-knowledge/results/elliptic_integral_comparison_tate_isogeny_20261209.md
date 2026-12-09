# A metrized elliptic comparison packet: Tate depth, polarized invisibility, and a global 4-isogeny

**PROVED** below: the exact local ambiguity in the given Tate test over \(\mathbb Q_p\); its integral recovery; an explicit global semistable family with fixed isogeny cost and unbounded discriminant change; and precise marked-tournament and cycle readouts. **Constructed test object:** the corresponding packet of standard elliptic realizations, with comparison maps and a metric. **OPEN:** descent to a universal absolute coefficient category and any Stepanov-type inequality.

This continues the [sharp polynomial comparator obstruction](stepanov_projective_comparator_sharp_degree_20261209.md) and extends the [finite Artin Gestalt test](gestalten_absolute_artin_shtuka_first_sector_20261208.md) to a concrete positive-weight packet, not to a Gestalt section. It uses the signed and marked information in the [elliptic point tournaments](elliptic_point_tournaments_4_10_11_20261129/README.md), [19/37 elliptic torsion layers](elliptic_19_37_ternary_ferrers_20261208.md), and [arithmetic bracket atlas](arithmetic_comparison_atlas_20261208/README.md). The earlier [marked voltage test](moore_packet_voltage_berggren_trefoil_20261209.md) is a particularly close methodological parallel: lower reductions can erase a shear without erasing it integrally. The local identifications below use [Tate uniformization and the corresponding monodromy](https://openmaths.org/courses/AG-LTF/support/AG-LTF--l-functions-rationality-and-the-functional-equation.html) and the [integral monodromy pairing on the Tate lattice](https://www.wstein.org/papers/compgrp/compgrp/node7.html).

## 1. Exact classification of the local loss

Fix an odd prime \(p\) and Tate parameters \(q,q'\in\mathbb Q_p^\times\) of positive valuations \(n,n'\). For every coefficient prime \(\ell\), the polarized Tate lattice is an extension of \(\mathbb Z_\ell\) by \(\mathbb Z_\ell(1)\) with Kummer class \(\kappa_\ell(q)\). Any equivariant isomorphism must take the cyclotomic subline to the cyclotomic subline: the composite to the trivial quotient is zero by nontriviality of the cyclotomic character; applying the inverse gives equality. Polarization forces its scalars on subline and quotient to be \(u,u^{-1}\), and the extension comparison is equivalent to
\[
                      \kappa_\ell(q')=u^2\kappa_\ell(q).
\]
Here \(u\in\mathbb Z_\ell^\times\) for integral isomorphism, or \(u\in\mathbb Q_\ell^\times\) after rationalization.

**Exact ambiguity.** Suppose every polarized integral realization for \(\ell\ne p\) agrees and the polarized rational \(p\)-adic realizations agree. Then, after possibly swapping \(q,q'\),
\[
                               q'=q^{p^{2j}}\quad(j\ge0).
\]
Conversely every such power gives the stated agreement. Indeed the valuation projection of Kummer gives \(n'=u^2n\). Thus \(v_\ell(n')=v_\ell(n)\) away from \(p\), so \(n'/n=p^a\) for an integer \(a\); at \(p\) rational polarization forces \(a\) even. After swapping, write \(m=p^{2j}\). At each \(\ell\ne p\), the same valuation identity forces \(u^2=m\); these Kummer classes together distinguish the \(\mu_{p-1}\) part of \(q'p^{-n'}/(q p^{-n})^m\). At \(p\) they distinguish the principal-unit part, because \(\log/p\) identifies \(1+p\mathbb Z_p\) with \(\mathbb Z_p\), which embeds in its rationalization. To see the projections directly use \(\mathbb Q_p^\times=p^\mathbb Z\times\mu_{p-1}\times(1+p\mathbb Z_p)\) and its pro-\(\ell\) completion. Hence \(q'=q^m\); conversely \(u=p^j\) supplies every required comparison. If the rational \(p\)-adic comparison is **not** required to preserve polarization, the same proof gives arbitrary powers \(p^j\) up to swapping, since the two graded scalars can be independent. The polarized version explains the square in the supplied example, rather than merely reproducing it.

Integral \(p\)-adic agreement forces \(j=0\) in the polarized classification. More generally, **the full collection of integral realizations recovers \(n\)**: take the \(\ell\)-valuation of the image of the Kummer class under the local valuation map for each \(\ell\). These valuations are invariant under unit changes of frame, and assemble into the positive integer \(n\). One cannot substitute a fixed torsion level for the \(p\)-adic lattice. In the explicit sequence \(q_j=p^{p^{2j}}\), all \(q_j\) with \(2j\ge h\) have the same split comparison modulo \(p^h\); nevertheless the largest exponent of a rational \(p\)-power torsion point is exactly \(2j\). For this last assertion the class of a representative \(z\) of exact order \(p^h\) has \(z^{p^h}=q_j^a\) with \(p\nmid a\): otherwise taking down one level gives a \(p\)th root of unity, and \(\mathbb Q_p\) has none nontrivial. Valuation now gives \(h\le2j\), and the explicit power root gives sufficiency. The \(j=0,1\) examples have discriminant valuations \(1,p^2\), respectively, and the same conductor exponent 1. The \(p\)-torsion test sees the first jump, not the whole tower.

## 2. A global family at exact, constant relative Hodge cost

Let \(s\) be any positive odd integer, set \(b=s^2\), \(r=(4s-1)^2\), \(R=(4s+1)^2=r+16s\). Start at
\[
                E_0:\quad y^2+xy=x^3+4b x^2+b x.
\]
There are degree-two isogenies \(E_0\to E_1\to E_2\) with composite cyclic of degree four. The globally minimal discriminants are
\[
  \Delta_0=s^4 rR,\qquad \Delta_1=s^2 r^2 R^2,\qquad
  \Delta_2=-s rR^4.
\]
All three have good reduction at 2 and multiplicative reduction at precisely the odd primes dividing \(s(16s^2-1)\). Every such prime has conductor exponent 1.

**Equations and normalization.** On the short models \(Y^2=X(X^2+AX+B)\), use the kernel \((0,0)\) and the explicit map
\[
 X'=X+A+B/X,\qquad Y'=Y(1-B/X^2).
\]
Its target has coefficients \((-2A,A^2-4B)\); substitution proves the identity and the map preserves \(dX/(2Y)\). Its two generic preimages are exchanged by the kernel, or directly by \(X\mapsto B/X,\ Y\mapsto-BY/X^2\). Starting with \((A,B)=(1+16b,16b)\) gives short \(E_1\) with the two additional roots \(r,R\). The dual kernel on \(E_1\) is the root 0, since the other two 2-torsion points of \(E_0\) both map there. Choose the root \(r\) for the second kernel. Translating \(X\) by \(r\) leaves \((A,B)=(r-16s,-16sr)\), giving short \(E_2\) with coefficients \((-2(r-16s),R^2)\). The composite kernel is not \(E_0[2]\) since the second kernel is not the dual, hence it is cyclic.

For each short equation use \(X=4x+t,\ Y=8y+4x\), with \(t=0,1,1\) respectively. The coefficients of the resulting \(y^2+xy=x^3+a_2x^2+a_4x+a_6\) are
\[
  a_2=(3t+A-1)/4,\quad a_4=(3t^2+2At+B)/16,\quad a_6=(t^3+At^2+Bt)/64.
\]
For \(E_1\) these are \((-8b,16b^2-6b,b(4b-1))\). For \(E_2\), \(r-1\equiv0\bmod8\); the constant numerator is \((r-1)^2+32s(1+r)+256s^2\), the linear numerator is \((r-1)(r-3)+64s+32rs+256s^2\), and the quadratic coefficient is integral since \(r\) is odd. This proves integrality. Divide the short discriminants \(16 B^2(A^2-4B)\) by \(2^{12}\), giving the display. At odd discriminant primes, \(\gcd(s,4s\pm1)=1\) and \(\gcd(4s-1,4s+1)=1\), and \(c_4=16(A^2-3B)\) on each short model is a unit: \(B\) and \(A^2-4B\) do not simultaneously vanish there, and in either case \(c_4\) is a unit. The new models are therefore minimal at every prime. The conversion multiplies all short-model differentials by the same factor 2, so each isogeny still pulls the target Néron differential back to the source Néron differential.

Write \(\|\omega\|^2=(i/2)\int_{E(\mathbb C)}\omega\wedge\bar\omega\). Integration along a degree-four covering now gives exactly
\[
   \|\omega_2\|=\|\omega_0\|/2,\qquad
   h_F(E_2)-h_F(E_0)=\log2,\qquad
   \left|\Delta_2/\Delta_0\right|=(4s+1)^6/s^3 .
\]
These curves are semistable, so there is no stable-versus-unstable height correction. For \(s=p^k\) the local discriminant exponent at that odd prime goes from \(4k\) to \(k\). In the reverse direction this gives an arbitrarily large *increase* in that local multiplicity at constant relative Hodge cost. The global discriminant ratio is also unbounded in the displayed forward direction. The absolute heights are not asserted bounded.

The isogeny carries all rational realizations and all local Euler factors. In addition, dividing its map by 2 gives a **polarized integral isomorphism for every \(\ell\ne2\)** and a polarized rational comparison also at 2: pullback of the principal polarization has multiplier 4, and the degree is a unit at the odd coefficient primes. In particular, the **integral \(p\)-adic** comparison does not see the change \(4k\to k\) at an odd degeneration prime \(p\); the integral **2-adic** one sees it, via \(v_2(4k)-v_2(k)=2\) in tame monodromy. This complements the local \(q\to q^{p^2}\) test: the boundary prime and the coefficient prime can be different. Keeping only the matching-coefficient integral fiber at each bad place is not a safe substitute for the full monodromy lattice.

## 3. The one-curve packet, with all three requested readouts

Take \(s=3\), so \(E_0:y^2+xy=x^3+36x^2+9x\). The following packet is defined using actual realizations, not by arbitrarily attaching matrices:

* **Common carrier.** Integral Betti homology with intersection pairing and complex conjugation; all global \(T_\ell E_0\) with Weil pairing, linked to the Betti lattice via one \(\overline{\mathbb Q}\hookrightarrow\mathbb C\) (take \(z\mapsto\exp(2\pi i z)\) for the compatible roots-of-unity identifications). Keep rational de Rham cohomology, its Hodge line and the Betti–de Rham period comparison, so the metric is on the same marked line.
* **Good \(p\).** Use the smooth model with actual Frobenius (equivalently its crystalline cohomology and the matching prime-to-\(p\) realization). For the arithmetic action on the Tate module of points the polynomial is \(1-a_pT+pT^2\), where \(a_p=p+1-\#E_0(\mathbb F_p)\). Direct point enumeration gives \((a_2,a_5,a_7,a_{17},a_{19})=(-1,-2,0,-6,-4)\); the construction gives the polynomial at every good prime, not just these checks.
* **Bad \(p\).** Over the split field, retain the integral Tate 1-motive with its period map \(1\mapsto q_p\), together with the monodromy \(\mathbb Z\to\mathbb Z,\ 1\mapsto n_p=v_p(q_p)\) and the local differential line. When nonsplit, retain the unramified quadratic descent, including inversion on the torus and the period lattice. Its geometric component group is the cokernel of this map. The three primes are \(3,11,13\); the types are split \(I_4\), nonsplit \(I_2\), split \(I_2\). In the short model the tangent square class at the node is 1 at 3 and \(-1\) at 11 and 13. Thus the factors are \((1-T)^{-1},(1+T)^{-1},(1-T)^{-1}\); the conductor is \(429\). The partner \(E_2\) has the same factors and conductor but exponents \(1,2,8\), respectively. In particular global Euler data do not even tell where the multiplicity has moved inside the same bad support.
* **Infinity.** Keep \(\mathbb Z\omega\) with the positive Hodge metric above. If the period lattice is \(\Omega(\mathbb Z+\tau\mathbb Z)\), \(\Im\tau>0\), its norm square is \(|\Omega|^2\Im\tau\). This is a genuine metric under the marked period comparison, not an extra coordinate adjusted to the discriminant. The degree-four comparison computes its ratio without guessing any periods.

These are compatible by provenance from one algebraic curve via standard realization/period maps, and carry isogeny maps as above. This is not yet descent on a Gestalt covering site; existence of this packet does not construct an intrinsic absolute shtuka.

## 4. Exact tournament and odd-cycle dictionary

At a split bad place \(p\) and coefficient \(\ell\ne p\), choose a generator of the pro-\(\ell\) tame inertia quotient and bases compatible with the pairing. In that chart its action is \(U(n)=\left(\begin{smallmatrix}1&n\\0&1\end{smallmatrix}\right)\), allowing an \(\ell\)-adic unit on \(n\) if the generator changes. Take the marked rows \(w_i=U(n)^i e_2\) for integer \(i=0,\ldots,L-1\). In the canonical numeric chart
\[
                        [w_i,w_j]=n(i-j).
\]
Thus the sign tournament is always the same transitive one for \(n>0\), while the ideal of all two-row determinants is \((n)\) for \(L\ge2\). In the actual \(\ell\)-adic chart keep the determinant ideal/valuation rather than assigning signs to \(\ell\)-adic numbers. For every \(m\ge1\), the binary comparison Gram \(\bigl[\,w_i\equiv w_j \pmod{\ell^m}\,\bigr]\) has rank
\[
                 \min\bigl(L,\ell^{\max(m-v_\ell(n),0)}\bigr)
\]
over \(\mathbb R\): it is the Gram of one-hot residue rows with exactly that many nonempty classes. This is a literal instance of the earlier marked valuation trees and [binary occupancy Gram](collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md). It also gives the least precision \(m=v_\ell(n)+1\) at which two consecutive marks can separate. At \(\ell=p\), use the valuation projection of the Kummer class, not a prime-to-\(p\) tame generator.

On the geometric side, \(I_n\) has a cycle of \(n\) components (use a loop for \(n=1\) and two parallel edges for \(n=2\)). The reduced incidence Gram is the reduced cycle Laplacian. Its determinant is \(n\): deleting one of the \(n\) edges gives all spanning trees, or use the path tridiagonal determinant recurrence. The cokernel is cyclic because the Laplacian relations give equal consecutive differences, one generator killed by \(n\). This makes the cycle discriminant literally the same integer as the rank-one monodromy discriminant, with either parity of \(n\). A nonsplit descent acts by \(i\mapsto-i\) on the component group and may leave just \(\gcd(2,n)\) rational components; that count is not the geometric length. Similarly, an unweighted orbit rule on a fixed number of marked vertices is not a surrogate for the component index. These are exact connections with the tournament signs, residue refinements and cycle Gram, not transfers of a Hamilton-path count to an elliptic discriminant.

## 5. The inequality still owed

With \(\Delta_{\rm mod}(\tau)=e^{2\pi i\tau}\prod_{j\ge1}(1-e^{2\pi i j\tau})^{24}\), set \(C_\infty(\tau)=-\log((2\pi)^{12}|\Delta_{\rm mod}(\tau)|(\Im\tau)^6)\). The standard period identity, in this normalization, is
\[
              \sum_p n_p\log p=\log|\Delta_{\min}|=12h_F-C_\infty(\tau).
\]
For instance it follows from the uniformization discriminant \(\Delta(E,\omega)=(2\pi)^{12}\Omega^{-12}\Delta_{\rm mod}(\tau)\) and the norm square above; compare the [elliptic height/modular discriminant formula](https://www.ams.org/proc/2021-149-06/S0002-9939-2021-15376-8/S0002-9939-2021-15376-8.pdf). This normalization keeps the real cusp term separate. In the example, \(12h_F\) varies by \(12\log2\) while \(\log|\Delta|\) varies without bound, so that real term cannot be silently discarded in a *relative* comparison. Exact finite-place multiplicity has become accessible without the degree growing with \(p\); however the packet gives an identity, not an upper bound.

A concrete next Stepanov benchmark is to produce an integral comparison section **outside the isogeny direction**, prove that a specified minor survives, and bound its independently normalized global norm so that the measured excess
\[
                 12h_F-C_\infty-(6+\varepsilon)\log N
\]
is uniformly bounded in the semistable sector. This is a Szpiro-type target, not a conclusion. The global 4-isogeny is a hostile test for candidate inequalities expressed only through traces or through relative Hodge norm. The local polarized classification is a hostile test for definitions using bounded truncation or rational local fibers. Neither substitutes for constructing a low-cost comparison across genuinely different isogeny classes.
