# A nonradical proper carry chart realizes every decreasing two-prime face square

2026-12-10. The [squarefree residue carry rigidity](https://github.com/eliottcassidy2000/math/commit/1e727161431defb4b7e57b2868ebf448d7e84bc3) and [Fermat's relative-cube theorem](https://github.com/eliottcassidy2000/math/commit/53a4ab2e92345612a6cd3c96452e7ab6e6677dfd) force a union rule on the missing faces. A nonradical thickening can escape it at a named weight while keeping the same radicals for every nonzero residue.

**Theorem.** Fix distinct primes \(p,q\) and any finite named simplicial square of inclusions with source \(D\), successors \(A,B\), and common target \(C\), with \(A,B\subseteq D\) and \(C\subseteq A\cap B\). There is a proper integral carry-model test scheme with commuting power lifts whose actual marked coherent Čech square is the square of augmented cochain restrictions on \(D,A,B,C\). There is **no** hypothesis \(D=A\cup B\). The construction works when one prime is 2. These are coefficient-marked test charts, not a realization of actual absolute shtukas.

## Use the positive residue itself as the nilpotent-coordinate weight

Assume \(p<q\), put \(M=p^2q^2\), and mark the positive exact residues \(1,p,q,pq<M\). Let \(E_1,E_p,E_q,E_{pq}\) be the transverse Stanley–Reisner ideals of \(D,A,B,C\), in that order. Use transverse projective-line coordinates \(x_i\) as in the earlier construction and one additional projective-line coordinate \(w\).

For \(1\le j<M\), define \(K_j\) to be the sum of the products \(E_{r_1}\cdots E_{r_h}\) over positive marked \(r_\nu\in\{1,p,q,pq\}\) whose **ordinary integer sum** is \(j\). Set the transverse residue ideal
\[
 I_j=\mathcal O(-jD_w^0)K_j+\mathcal O(-(j+1)D_w^0),
 \qquad I_0=\mathcal O .
\]
On the affine zero chart this is \(w^jK_j+(w^{j+1})\); away from \(w=0\) it is the unit ideal. At every nonzero residue its radical is exactly \((w)\) locally near zero. Thus the reduced residue data never distinguish the input square.

There is no generator pollution at the four marked residues:
- \(K_1=E_1\).
- For \(K_p\), a summation other than the singleton \(p\) consists entirely of ones, and its product lies in \(E_p\).
- For \(K_q\), a summation other than the singleton \(q\) uses only \(p\)'s and ones, and must use at least one one because \(q\) is not a multiple of \(p\). Its product lies in \(E_q\) since \(E_1\subseteq E_q\).
- At \(pq\), every allowed input ideal lies in \(E_{pq}\); the singleton \(pq\) supplies equality.

These are ideal containments since the stated inclusions of complexes reverse for Stanley–Reisner ideals.

## Proper algebra, exact cochains, and maps

Use the same finite normalization map \(t=z^M\) and summands with frames \(z^j\) at zero and \(z^{j-M}\) at infinity. Replace its residue summands by their \(I_j\)-submodules. In an unwrapped addition, \(K_j K_k\subseteq K_{j+k}\) by concatenation of ordinary-sum expressions, and terms with a factor from a higher \(w\)-power already have weight at least \(j+k+1\). When the addition wraps, the weights are at least \(j+k\ge (j+k-M)+1\), so the entire product lands in the imposed baseline high power; residue zero is automatic. This checks the sheaf-algebra multiplication in both \(t\)-frames. It is a finite algebra on the proper product of projective lines, a subalgebra of the normalization's function field and equal to the normalization on the dense torus. Its spectrum is therefore proper and integral. The monomial power maps preserve it because on each local frame they send a generating monomial to its power. They commute, and mod their respective primes they are the actual absolute Frobenius.

Apply the usual transverse negative infinity twist in the \(x_i\)'s, and the same growing positive last-coordinate twist as in the [proper carry construction](fermat_proper_integral_frobenius_face_gluing_20261210.md). No \(w\)-twist is needed: the normalization quotient is zero on the \(w\)-infinity chart and on its overlap because the ideal contains a power of \(w\). On the \(w\)-zero chart the quotient residue \(j\) at the **marked \(w\)-weight \(j\)** is precisely \(\mathcal O/(K_j)\) in the remaining transverse coordinates. Use the monomial \(z^j w^j\) and transverse \(x\)-weight zero. The earlier Čech computation applies verbatim in the \(x_i\)'s; the \(w\)-cover contributes just the one zero-chart factor and no extra degree. Thus, at each of the four marks, the actual cochain complex is the corresponding augmented simplicial complex (with the familiar Čech shift), over \(\mathbf Z\) and compatibly under coefficient change.

The \(p\)- or \(q\)-power sends \(z^jw^j\) to \(z^{pj}w^{pj}\) or \(z^{qj}w^{qj}\) respectively, and it preserves the zero-weight unit frames in the \(x_i\)'s. At the four named weights its maps are exactly the specified restrictions. For instance \(D\) may be a sphere while \(A,B,C\) are void, which violates the reduced face-grid union rule but now occurs as the marked cochain diagram. The proof uses positive integer sums at the marks, not only their local valuations; it does not assert arbitrary higher-dimensional grids.

Archive draws: [Kaprekar lift obstructions](https://github.com/eliottcassidy2000/math/commit/0d9c23fa) for isolating the first prohibited sum; [Platonic slice obstructions](https://github.com/eliottcassidy2000/math/commit/e4155258) for separating the named graded slice from its support; [local cusp obstructions](https://github.com/eliottcassidy2000/math/commit/ee200925) for distinguishing residual holes in a numerical semigroup from the limiting support.
