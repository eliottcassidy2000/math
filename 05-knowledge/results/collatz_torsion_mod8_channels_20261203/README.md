# The mod-eight table clock on two-sheeted elliptic torsion

## The two bits in the table

Write an odd table size \(m>1\) uniquely as \(4n+\epsilon\), \(\epsilon=\pm1\), \(n>0\). As in the [signed table clock](../chanpak_collatz_norm_clock_20261115/TABLES.md), the central indices \((m-1)/2,(m+1)/2\) have products \(\pm4^{-1}\) modulo \(m\); their least positive residues are \(n,3n+\epsilon\) in either order. On the positive magnitude \(n\), use \(C_\epsilon(n)=n/2\) if even and \(3n+\epsilon\) if odd. The negative integer sheet of the ordinary plus map is the minus map on positive magnitudes. By the quadratic supplementary laws, valid as Jacobi symbols also for composite odd \(m\),
\[
 ((-1)/m)=\epsilon,\qquad (2/m)=(-1)^n .
\]
The ordered residues \(1,3,5,7\bmod8\) therefore give respectively \((+,{\rm even}),(-,{\rm odd}),(+,{\rm odd}),(-,{\rm even})\). In the even cases \(3n+\epsilon\) is still the other middle entry, not the actual endpoint of the arrow. In modulus 7 the actual arrow is \(2\to1\) on the minus magnitude sheet, or \(-2\to-1\) on the signed integer line; the central entries are 2 and 5. The sign of a freely prescribed modular affine map is not forced by its modulus without this address convention.

## Central sheet swap and determinant reversal are different

On the [doubled torsion chart](../bsd_fair_torsion_sheet_circuits_20261203/), take square-scalar classes of nonzero vectors in \(E[\ell]\), \(\ell\equiv3\bmod4\), and orient two distinct fibres by the Legendre character of their determinant, leaving same-fibre edges undecided. A basis or Weil pairing generator is needed for an oriented chart; switching its determinant by a nonsquare takes the converse.

The scalar \([2]\) has determinant \(4\); it never changes a cross-fibre arc and it does not move projective directions. Yet it swaps every sheet at \(\ell\equiv3\bmod8\) and fixes all sheets at \(\ell\equiv7\bmod8\). Thus \(\ell=3,7\) have the same minus choice, but distinct parity and scalar responses. The reciprocal laws here concern \(m\) or \(\ell\) as denominator, not a literal elliptic Frobenius at the torsion prime \(\ell\).

A fixed chart at any such \(\ell\) can carry **all four** table states. Use the commuting involutions \(R=\operatorname{diag}(1,-1)\) and \(S=-I\). The former reverses every cross-fibre arc and fixes the marked port \([e_1]\); the latter preserves the arcs and swaps the port with its other sheet. They generate a faithful Klein four action, allowing converse as well as preservation. Encode \(m\) by
\[
 R^{(1-((-1)/m))/2}S^{(1-(2/m))/2}.
\]
Multiplication of odd table labels composes these two-bit operations by XOR. One marked determinant comparison reads the \(R\) bit and the anchored port reads the \(S\) bit. This is a representation of the label clock, not an assertion that multiplication of moduli composes the full Collatz arrows.

## Three gates and two independent prime readers

For the shortcut version, once the **actual integer parity** has been supplied, put the following matrices on a marked affine coordinate of the torsion chart:
\[
 M_0=\begin{pmatrix}1&0\\0&2\end{pmatrix},\quad
 M_\pm=\begin{pmatrix}3&\pm1\\0&2\end{pmatrix}.
\]
They send the coordinate to \(x/2\) or \((3x\pm1)/2\). Work at \(\ell>3\) for invertibility. Their orientation signs are \((2/\ell)\) and \((6/\ell)\), independent of the odd-step sign. The actual two sign gates differ by a projective translation of one unit at the output; a marked affine port sees that difference. The even/odd determinant signs, for \(\ell\equiv7,11,19,23\bmod24\), are respectively \((+,-),(-,-),(-,+),(+,+)\), by quadratic reciprocity. A word with \(L\) shortcut steps, of which \(o\) are odd, transports determinant sign
\[
 (2/\ell)^L(3/\ell)^o .
\]
The \(\ell=7\) chart reads \(o\bmod2\), whereas the \(\ell=11\) chart reads \(L\bmod2\). For odd-to-odd words simply use the matrices \(\begin{pmatrix}3&\pm1\\0&2^{k_i}\end{pmatrix}\), giving the sign \((3/\ell)^r(2/\ell)^K\) for \(r\) odd steps and \(K=\sum k_i\) halvings. These signs are word summaries, not the word. Any fixed finite bank of odd moduli cannot choose the actual parity even at step 1: \(x,x+M\) have identical residues and opposite parity for their odd common modulus \(M\). It is the original table-size address modulo 8 that provides this separate bit.

## Literal Frobenius needs a separate mod-eight channel

At a good prime \(p\ne\ell\), the determinant of elliptic Frobenius on \(E[\ell]\) is \(p\bmod\ell\) by the [Weil pairing](https://math.mit.edu/classes/18.783/2023/LectureSlides23.pdf). Hence its orientation sign is \((p/\ell)=(-1/p)(\ell/p)\); it does not universally equal the table sign \((-1/p)\). There is a sharp independence statement. If \(E/\mathbb Q\) has surjective mod-\(\ell\) image, its maximal abelian division-field quotient is the determinant: conjugation by diagonal matrices shows the derived subgroup of \(\mathrm{GL}_2(\mathbb F_\ell)\) contains both elementary unipotent subgroups and hence is \(\mathrm{SL}_2\). The corresponding subfield is \(\mathbb Q(\zeta_\ell)\). Consequently \(\mathbb Q(E[\ell])\) and \(\mathbb Q(\zeta_8)\) intersect trivially, and Chebotarev in their compositum gives all four table states in equal proportions within each good mod-\(\ell\) Frobenius conjugacy class. Thus even complete mod-\(\ell\) Frobenius need not reveal either actual table bit. If wanted arithmetically rather than as an external address, the missing channel is precisely \(\mu_8\), supplied by the Weil pairing on \(E[8]\): Frobenius signs on \(i,\sqrt2\in\mathbb Q(\zeta_8)\) are the two table characters. This is an exact separation of routing information from time/parity information, not a Collatz convergence claim.

Run the [checker](check.js) with Node.js.
