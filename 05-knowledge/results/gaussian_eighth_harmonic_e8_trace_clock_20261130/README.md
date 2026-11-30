# The Gaussian eighth harmonic: a rank-eight factor and its dyadic trace clock

2026-11-30. Continues [the arbitrary-field Hecke benchmark](../hecke_grh_dyadic_twist_packet_20261130/) and the [3/4–10/11 reciprocity chart](../f1_reciprocity_petersen_paley_20261130/). Keep the different 8s typed: dimension, harmonic degree, number of sectors, starting 2-adic precision, and orbit length do not mean the same thing. Two links below are exact modular-form identities; a third is an exact phase quotient with different clocks from the tournament count problem.

## 1. The rank-eight lattice occurs in the formula itself

Write
\[
 f_d(\tau)=\tfrac14\sum_{a,b\in\mathbb Z}(a+ib)^d q^{a^2+b^2},
 \qquad q=e^{2\pi i\tau},\quad d=4,8.
\]
These are the Gaussian CM cusp forms of weights 5 and 9, level 4 and character \(\chi_{-4}\), by the standard harmonic theta transformation for the square lattice. Their unitary Hecke characters are the fourth and eighth powers of \(z/|z|\); see [Rudnick–Waxman](https://arxiv.org/abs/1705.07498), and [the Gaussian source in the GRH workbook](https://ultronozm.github.io/grh-workbook/20261125T016500--hecke-operators-and-theta-lifts__workbook.html). With \(E_4(\tau)=1+240\sum\sigma_3(n)q^n=\Theta_{E_8}(\tau)\), there is the exact identity
\[
 \boxed{f_8(\tau)=f_4(\tau)\,
  \frac{E_4(\tau)-5E_4(2\tau)+16E_4(4\tau)}{12}.}
\]
In particular the last coefficient is **4/3**. It belongs to a weight-4 correction on the dyadic tower, not to the proof of Bott periodicity. Here neither the appearance of \(E_8\) nor the coefficient \(4/3\) is a visual analogy.

**Proof.** The right side is in the same weight-9 space as the left side. The \(\Gamma_0(4)\) index is 6, so the valence bound is \(9\cdot6/12=4.5\): matching coefficients through \(q^4\) proves equality. In detail \(f_4=q-4q^2+0q^3+16q^4+\cdots\), \(f_8=q+16q^2+0q^3+256q^4+\cdots\); the correction begins \(1+20q+80q^2+560q^3\). The replay also checks the identity through degree 90. The indexed \(\sigma_3\)-combination is positive: for \(n=2^v u,\ u\) odd, the nonconstant coefficient divided by \(20\sigma_3(u)\) is 1 at v=0, 4 at v=1, and \((40\cdot8^{v-1}-12)/7\) at v≥2. Thus the known \(f_4=\eta(\tau)^4\eta(2\tau)^2\eta(4\tau)^4\) and the correction are positive on the positive imaginary axis. This gives a second proof of the earlier no-real-zero result for the completed \(f_8\) Mellin transform. A product of \(q\)-series is **not** a product of their \(L\)-functions; it convolves additive indices.


The rank-eight factor can also be read through the old Fano, Hamming, and Golay-code comparisons. Index eight binary sites by \(\mathbb F_2^3\), and let \(C\) be the code of evaluations of the 16 affine linear functions. Its word weights are 0, 4 (14 words), and 8. It is self-dual since the overlap of two affine supports is always even and its dimension is four. Construction A in this explicit case is the lattice \(2^{-1/2}\{x\in\mathbb Z^8:x\bmod2\in C\}\); it is even by the double-even code weights and unimodular by its index 16 before scaling. Its unweighted theta series has constant 1 and weight four, hence equals \(E_4\). Equivalently \(E_4=X^8+14X^4Y^4+Y^8\) for \(X=\sum_{n\ {\rm even}}q^{n^2/4}\), \(Y=\sum_{n\ {\rm odd}}q^{n^2/4}\). The same eight Fano-addressed code sites therefore occur inside the correction in §1 via this weight enumerator; no such identification was needed for the distinct 24-site Golay code.

A second \(E_8\) identity uses the **same polynomial**, not its unweighted theta factor. In the usual \(D_8\cup (D_8+(1/2)^8)\) coordinates take \(P(x)=\Re(x_1+ix_2)^8\), harmonic on \(\mathbb R^8\). The weighted theta series has weight 12 on the full modular group, so
\[
 \sum_{x\in E_8}P(x)q^{|x|^2/2}=120\,\Delta(\tau).
\]
On the first shell (240 roots), the integral roots with both of the first coordinates nonzero contribute \(4\cdot16=64\), those with exactly one contribute 48, and the 128 half-integral roots contribute \(128/16=8\). This gives the first coefficient 120. The general weighted-theta and shell-design statement is classical; see [de la Harpe–Pache–Venkov](https://arxiv.org/abs/math/0505510). In those coordinates the pullback of \(P\) to the real coordinate two-plane is the Gaussian eighth harmonic, though the actual plane section of \(E_8\) is the parity-even Gaussian lattice, not all of \(\mathbb Z[i]\). Below degree 8 the \(E_8\) harmonic theta weights are too small to give a full-level cusp form; on the square lattice degree 4 already survives. The next allowed degree there is 8.

## 2. The two 8s in the prime phase: sectors and precision

For a split odd prime write \(p=a^2+b^2\), with a odd and b even, and \(u=((a+ib)/(a-ib))^4\), the eighth-power unitary value on one ideal. Its rational split-prime trace \(A_p=u+\bar u=2\cos(8\theta)\) is unchanged under the eight sign-and-coordinate-swap symmetries. Every generic lattice orbit has one representative \(0<b<a\) after dropping the parity convention; axes and diagonals have smaller orbits. This is the exact Gaussian version of the older [one-eighth multiplication-table fundamental region](../collatz_spectrum_equality_and_stitched_sheets_20261005.md): two independent sign flips and one swap, not eight independent bits. The lattice symmetry group is dihedral of order 8; the phase \(e^{8i\theta}\) on the full circle instead has a cyclic kernel of order 8. These are distinct groups.

Doubling the angle gives the familiar primitive right triangle
\[
\frac{(a+ib)^2}{p}=\frac{a^2-b^2+2abi}{p}.
\]
In particular \(p=5\) gives \(3,4,5\); applying two more doublings gives \(A_5=-1054/625\). For every split p,
\[
 2-A_p=\left[\frac{8ab(a^2-b^2)}{p^2}\right]^2,\qquad
 v_2(2-A_p)=6+2v_2(b).
\]
The first formula is \(2-2\cos(8\theta)=4\sin^2(4\theta)\). In \(\mathbb Z_2\), \(A_p\equiv2\bmod256\); the first precision that can separate split primes is modulo 512. At the prior **1024** precision, \(A_p=770\bmod1024\) for p≡5 mod8 and \(A_p=2\bmod1024\) for p≡1 mod8. This time the two branches are forced by an exact valuation and the latter distinction is not about being split versus inert: both branches are split in \(\mathbb Q(i)\). Rational inert primes have no first-degree term in this \(L\)-function.

**Full compatible trace image.** For the Cayley map \(C(t)=(1+it)/(1-it)\), put \(r=b/a\in 2\mathbb Z_2\). The quadrupling formula gives
\[
 u=C(8v),\qquad
 2v=\Phi(r):=\frac{r(1-r^2)}{1-6r^2+r^4},
 \qquad
 A_p=2-\frac{256v^2}{1+64v^2}.
\]
Indeed \(C(r)^4=C(4\Phi(r))\). The map \(\Phi\) is an odd bijective isometry of \(2\mathbb Z_2\): \(\Phi(r)=r+g(r)\), where the difference quotient of \(g(r)=(5r^3-r^5)/(1-6r^2+r^4)\) is divisible by 4 for even inputs. The denominators are units; contraction for \(r=x-g(r)\) gives the inverse at every level. The transform \(y\mapsto y/(1+64y)\) is an isometry with inverse \(z\mapsto z/(1-64z)\).

All displayed residue classes occur at infinitely many split rational primes. The classical fixed-ray-class prime ideal theorem (e.g. [Chebotarev and ray class reciprocity](https://math.mit.edu/classes/18.785/2016fa/LectureNotes26.pdf)) applies here because \(\mathbb Z[i]\) has class number one. For a modulus \(2^j\), choose a generator with odd real part; the only remaining unit ambiguity is simultaneous sign. Among the ray classes all even ratios \(b/a\bmod2^j\) occur equally often (for each ratio choose the same number of odd \(a\)). Inert prime ideals have density zero in this ordering by norm; conjugate split primes give the same trace. Consequently the relative density at each fixed precision \(m\ge8\) is the uniform \(v\bmod2^{m-8}\) pushed through the square and the isometry in the last formula. For example the two residues modulo 1024 each have density 1/2. The number of trace classes at precision \(m\) is the number of squares modulo \(2^{m-8}\). It obeys \(S_k=S_{k-2}+2^{k-3}\) for \(k\ge3\), with \(S_0=1,S_1=2,S_2=2\).

This supplies a limitation as well as a decoder. For any fixed dyadic trace class of positive density, the archimedean phase is still equidistributed on the circle. To prove it, lift to the finitely many ray classes, expand each class indicator in finite characters and use the fixed-character Hecke prime ideal theorem at every nonzero angular mode; multiplying by a finite ray character does not kill the nonzero archimedean mode. Weyl's criterion then gives the claim for split prime ideals; conjugation preserves the cosine and descends to rational primes. In particular every allowed finite trace class contains infinitely many positive and negative real traces. The exact dyadic decoder cannot replace the missing square-root estimate on the untwisted angular sum.

## 3. Phase squaring, cubing and the old ten-bit clock

On a norm-one phase, passing to its square sends trace x to \(x^2-2\), and cubing sends it to \(x^3-3x\). Thus the angular character is a genuine phase square of the fourth-power one; in \(L\)-language the split local symmetric square keeps eigenvalues \(u_4^2,1,u_4^{-2}\) and the new trace is the old trace squared minus two. This is a multiplicative, prime-by-prime fact, whereas the modular-form identity in §1 is additive at the coefficient level.

Cubing permutes the dyadic trace images. The group law in the normalized Cayley variable is
\[
 v\oplus w=(v+w)/(1-64vw).
\]
Multiplication by 2 raises \(v_2(v)\) by exactly one, and an odd multiplier preserves it. This parallels the older [marked cubing](../chanpak_joint_decimal_cube_20261128/) result, but the clocks emphatically differ. At modulus 1024 cubing fixes both Gaussian trace residues. For odd \(v\), precision \(m\ge11\) identifies exactly \(v\) modulo \(2^{m-9}\) up to sign: odd square equality modulo \(2^{m-8}\) is equivalent to that statement by factoring the difference of squares. Therefore the orbit period equals the least \(j\ge1\) with \(3^j\equiv \pm1\bmod 2^{m-9}\). Indeed for any odd phase parameter \(v\), the valuation of a group multiple by a nonzero integer \(h\) is \(v_2(h)\), by doubling and odd multiplication. The Cayley difference also preserves precision. This proves that the odd-parameter sector is a single orbit of length \(2^{m-11}\) at every \(m\ge11\), using the 2-adic order of 3; its first eight-cycle is at \(2^{14}=16384\), **not** at \(2^{10}=1024\). The earlier marked tournament clock has length eight at the latter precision because it retains a different coordinate.

## 4. What survives the wider analogies

| Earlier 8 | Exact transfer or boundary |
|---|---|
| Bott, the [4/3 theme](../chanpak_log_gap_bott_permanent_20261124/README.md), and the old octonion/Fano work | The correction in §1 really has \(4/3\) multiplying the scale τ ↦ 4τ of the rank-eight theta. Its root-shell moment uses the same degree-8 polynomial. Neither identity explains topological 8-periodicity or identifies the cyclic phase kernel with three independent binary signs. |
| [Schoenfeld's \(8\pi\) and ball volume](../schoenfeld_level11_torsion_flags_20261129/README.md) | There is an exact shared Gaussian normalization: if \(V(d)=\pi^{d/2}/\Gamma(1+d/2)\), the angular completion factor \(\pi^{-s-4}\Gamma(s+4)\) equals \(1/((s+4)V(2s+8))\). Its **argument shift** records harmonic degree; Schoenfeld's **constant** comes instead from zero densities and the squared half-log cutoff. |
| Eightfold Gaussian and prior multiplication-table compression | A true fundamental-domain calculation, with stabilizers on axes/diagonals. Like the previous symmetry quotient, the even observable survives, while the sign of the imaginary component does not. |
| Hidden eight sheets, [the 105 Atkin–Lehner cube](../cusp105_cube_moore57_eight_sheet_20261130/), and the 1024 tape | The cusp cube has group \(C_2^3\), the eighth power on a circle has kernel \(C_8\), and the conjugation-forgetting trace has a square-coordinate quotient. Their different orders of individual elements and different precision clocks rule out equating the three. |
| The 24-coordinate lattice theme | \(E_8^{\oplus3}\) multiplies the unweighted theta factor three times (weight 12), unlike Leech whose root shell is empty. The degree-8 weighted \(E_8\) theta is instead a cusp form of weight 12 on one rank-eight lattice; the matching weight comes from a different mechanism. |

The strongest proof target is still the untwisted complex-zero window. The exact \(E_8\) correction provides a candidate kernel in the additive Mellin description, and the dyadic phase calculation describes what local residue data can and cannot supply. Neither gives square-root cancellation, nor a GRH implication between the fourth and eighth characters.

Run `node replay.js` to check the Fourier expansion, root moment, dyadic trace images and clock through precision \(2^{18}\).
