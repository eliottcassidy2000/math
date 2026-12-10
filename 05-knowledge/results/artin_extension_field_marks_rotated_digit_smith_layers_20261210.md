# Extension-field Artin marks have rotated digit Smith layers

The prime-field mark hierarchy has a richer version for an extension field. Use an elementary abelian group whose additive group is that of \(W=\mathbb F_q^d,\ q=p^t\), but distinguish the \(\mathbb F_q\)-linear subgroups. Allow **unmarked subspaces over \(\mathbb F_q\)** and marks consisting of an additive character on any \(\mathbb F_q\)-linear subgroup of rank at most \(r\), \(1\le r\le d\). This restriction is intentional: the larger bank of all \(\mathbb F_p\)-linear subgroups is a different problem.

The new Smith rule uses the \(t\) rotations of the base-\(p\) digits. For each affine exponent vector \(b=(b_1,\ldots,b_d)\), \(0\le b_i\le q-1\), whose sum is not divisible by \(q-1\), let
\[
 D_j(b)=\sum_{i=1}^d {\rm rot}_j(b_i),\quad
 s_j=\left\lceil D_j/(q-1)\right\rceil,\quad
 E_r(b)=\sum_{j=0}^{t-1}\max(0,d-r+1-s_j).
\]
Here \({\rm rot}_j\) moves the first \(j\) least significant base-\(p\) digits to the high end, cyclically. The integral cokernel contains one factor \(\mathbb Z/p^{E_r(b)}\mathbb Z\) for each such vector, discarding \(E_r=0\). These are all the factors. Equivalently replace each \(b_i\) by \(q-1-b_i\): the same multiset is obtained from \(\sum_j\max(0,s_j-r)\). In particular the largest possible exponent for \(q>2\) is exactly \(t(d-r)\), witnessed by \(b=(1,0,\ldots,0)\) in the first formula. Each additional \(\mathbb F_q\)-marked direction removes one unit from **each still active p-digit grade**, not necessarily from all \(t\) grades.

## From additive characters to affine incidence

Use a nondegenerate \(\mathbb F_q\)-bilinear pairing on \(W\), followed by the field trace to \(\mathbb F_p\). It identifies the additive character addresses with \(W\). Restricting a character to an \(\mathbb F_q\)-linear subgroup of rank \(r\) imposes \(r\) field-linear affine equations: if a trace pairing vanishes against every vector in that subgroup it also vanishes against all scalar multiples, hence the \(\mathbb F_q\)-valued pairing itself vanishes. Thus a marked row is an affine codimension-\(r\) indicator. Coarser marked flats are disjoint unions of rank-\(r\) flats' cosets, and adding them does not change the lattice.

The unmarked subspace indicators span the scalar-invariant functions integrally, using the origin and the nonzero projective rays. Over \(R=\mathbb Z_p[\mu_{q-1}]\) the scalar action splits into Teichmüller character blocks, since \(q-1\) is a unit. The unmarked ray rows pair to zero with each noninvariant block and saturate the invariant block (a ray sum multiplies its common scalar-invariant value only by \(q-1\)). Smith exponents over this unramified ring are the same as over \(\mathbb Z_p\). There is no torsion away from \(p\): the affine incidence result cited below gives this even before adding the unmarked probes, or one can sum appropriate flat stars and differences.

## Read the rotations from the affine Smith basis

Use [Chandler–Sin–Xiang's projective monomial weights and affine reduction, Theorems 3.3 and 8.2](https://arxiv.org/abs/math/0312506). The affine Smith basis comes from the projective monomials on the chart \(x_0=1\) with an exponent \(b_0\in\{1,\ldots,q-1\}\) chosen so the total degree is a multiple of \(q-1\). The affine incidence map here is to flats of dimension \(d-r\); their projective vector dimension in the completion is \(d-r+1\).

For a noninvariant affine exponent vector, \(b_0\) is between 1 and \(q-2\). Simultaneous digit rotation multiplies every exponent modulo \(q-1\) by a power of \(p\). Therefore the rotated affine degree \(D_j\) remains nonzero modulo \(q-1\), and the rotated \(b_0\) is the unique number in \(1,\ldots,q-2\) that completes \(D_j\) to its next multiple of \(q-1\). The type entry in the cited monomial formula is exactly \(s_j\). This gives \(E_r\) as stated. Each affine monomial is a scalar eigenvector of character \(u\mapsto u^{\sum b_i}\), so restricting the Smith filtration to noninvariant scalar summands removes exactly the discarded degree classes. Complementing all the projective exponents sends \(s_j\) to \(d+1-s_j\) and preserves noninvariance, proving the alternative formula.

Examples with \(q=4\): at \(d=2,r=1\) the cokernel is \((\mathbb Z/2)^2\oplus(\mathbb Z/4)^4\). At \(d=3,r=1\) it is
\[
 (\mathbb Z/2)^6\oplus(\mathbb Z/4)^{18}
 \oplus(\mathbb Z/8)^6\oplus(\mathbb Z/16)^6 .
\]
At \(d=3,r=2\) it drops to \((\mathbb Z/2)^6\oplus(\mathbb Z/4)^6\). Direct integer pivot elimination modulo successive powers of two reproduces the first two cases (including units, the multiplicities were \(10,2,4\) and \(28,6,18,6,6\)). The rotated grades explain why an extra field direction can erase either one or two binary levels on different modes of the same \(q=4\) chart.

## Exact inclusion between successive mark lattices

The same comparison yields more than the two standalone Smith spectra. The affine monomial basis used in the cited Smith proof is the **same domain basis for each flat dimension**; only its weights change. The row lattice is therefore diagonal in the corresponding dual monomial basis, over the unramified coefficient ring, for every rank \(r\) at once. On noninvariant modes it has entries \(p^{E_r(b)}\); on invariant modes the unmarked rays already make it the full lattice. Consequently
\[
 L_{r+1}/L_r \cong
 \bigoplus_{b\ \mathrm{noninvariant}}
       \mathbb Z/p^{A_r(b)}\mathbb Z,\qquad
 A_r(b)=\#\{j:s_j\le d-r\}.
\]
All groups are \(p\)-primary, so this local calculation determines the integral quotient. The same diagonal form gives actual integral containments
\[
 (L_r:p)\ \subseteq\ L_{r+1}\ \subseteq\ (L_r:p^t).
\]
The first follows because every mode of positive depth loses at least one unit; the second because at most \(t\) grades are active. In the extension-field examples both bounds can be strict (and in the prime field they coincide).

For \(q=4,d=3\), the first-rank upgrade has quotient \((\mathbb Z/2)^6\oplus(\mathbb Z/4)^{30}\): thirty modes lose both digits and six lose just one. The next upgrade has quotient \((\mathbb Z/2)^6\oplus(\mathbb Z/4)^6\). Thus 36 selected rank-two marks suffice and are necessary for the first upgrade, and 12 rank-three marks suffice and are necessary for the second. Indeed the allowed marks generate the quotient, so choose a subset giving a basis after reduction modulo \(p\); it generates the whole finite \(p\)-group by Nakayama, and no smaller subset can generate that many first digits.
