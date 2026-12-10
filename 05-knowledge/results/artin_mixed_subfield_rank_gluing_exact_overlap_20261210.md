# Changing the base field and adding marked directions: the exact overlap lattice

December 10, 2026. The [extension-field Smith formula](affine_subfield_scalar_marks_full_prime_power_smith_digits_20261210.md) computes each chart separately; the [successive-rank result](artin_extension_field_marks_rotated_digit_smith_layers_20261210.md) computes one type of change. Here the two changes are made together. Their sum is the expected joint chart, but their intersection can be strictly larger than the starting chart. The overlap is exactly a scalar-weight projection of the rank transport.

Let \(V=\mathbb F_q^d\), \(q=p^t\). In the character-address lattice \(\mathbb Z^V\), write \(L_{r,s}\) for the affine codimension-\(r\) mark lattice over \(\mathbb F_q\) plus the unmarked scalar-invariant rows for \(\mathbb F_{p^s}^{\times}\), \(s\mid t\). Choose \(r<r'\) and \(s\mid s'\mid t\), and form a square
\[
 A=L_{r,s'},\quad B=L_{r,s},\quad C=L_{r',s'},\quad D=L_{r',s}.
\]
Then \(B+C=D\). In general \(B\cap C\ne A\). For each reduced exponent tuple \(b\), write \(D_0(b)=\sum b_i\) and use \(e_r(b),e_{r'}(b)\) from the extension-field Smith formula. The overlap is exactly
\[
\boxed{\;
 (B\cap C)/A\ \cong\
 \bigoplus_{\substack{b:\ (p^s-1)\mid D_0(b)\\
                         (p^{s'}-1)\nmid D_0(b)}}
 \mathbb Z/p^{\,e_r(b)-e_{r'}(b)}\mathbb Z .
\;}
\]
Terms of order one are omitted. Thus only scalar modes fixed by the **smaller** field but not the larger field are read twice. Adjoining marks cannot repair this by pretending that the square is both a sum and an intersection.

On the 81-address example \(\mathbb F_9^2\), take \(s=1,s'=2,r=1,r'=2\). The overlap is
\[
(\mathbb Z/3)^{10}\oplus(\mathbb Z/9)^{10}.
\]
On \(\mathbb F_9^3\), for the same rank and subfield change, it is
\((\mathbb Z/3)^{56}\oplus(\mathbb Z/9)^{196}\).
These counts come directly from enumerating the reduced exponents: in base three rotate \(b_i\) by swapping its two digits, select total degree even but not divisible by eight, and add one carry for each of the two rotations whose total is at least eight. The same formula applies simultaneously to all nested subfields, not just the endpoints \(\mathbb F_p,\mathbb F_q\).

## Proof and the canonical correction

The sum identity is immediate from “mark rows plus unmarked invariant rows.” All relevant quotients are \(p\)-primary by the hyperplane point-star relation, so work \(p\)-adically. Scalar averaging over \(\mathbb F_{p^s}^{\times}\) is a projector \(E_s\) because its denominator \(p^s-1\) is a \(p\)-adic unit. For nested fields these projectors commute and \(E_sE_{s'}=E_{s'}\). Their difference \(E_s-E_{s'}\) projects precisely to the newly invariant sector, not to all coordinates lost by the old chart.

For an explicit Smith diagonalization, use the common **dual** of the projective Teichmüller monomial basis in [Chandler–Sin–Xiang](https://arxiv.org/abs/math/0312506). It works for the row lattices at all ranks because the same monomial domain basis diagonalizes each transposed point-incidence map, regardless of the bases used in its different targets. On nontrivial \(\mathbb F_q^\times\) sectors the projection to the affine chart is exact (points at infinity are fixed). This covers both the newly invariant and still noninvariant sectors; the \(\mathbb F_q^\times\)-invariant sector is already saturated in all four charts. Extension to the unramified ring does not change the elementary divisor exponents. One may use the complementary exponent labels of the Smith formula: they change the sign of the weight without changing the relevant divisibility tests.

On a newly invariant diagonal coordinate let \(e=e_r(b)\), \(f=e_{r'}(b)\). The four lattices have exponents
\[
(A,B,C,D)=(e,0,f,0).
\]
The intersection has exponent \(f\), so its quotient modulo \(A\) has order \(p^{e-f}\). In a still noninvariant coordinate the exponents are \((e,e,f,f)\) and the overlap is zero. In an already invariant coordinate all four are units. This proves the boxed formula.

In particular the natural correction to the joint readout is the exact sequence
\[
0\longrightarrow (B\cap C)/A
\longrightarrow B/A\oplus C/A
\longrightarrow D/A\longrightarrow0
\]
where the two middle copies of a shared class enter with opposite signs. There is also a canonical way to **not count those classes twice**: assign all newly invariant modes to the field-change report \(B/A\), and retain from the rank-change report \(C/A\) only its projection by \(1-E_s\). On \(p\)-primary groups these averaging denominators are invertible units, so this rule applies to the integral finite quotients, not just to rational spans. It gives a direct sum presentation of \(D/A\) with precisely the necessary information retained in each half of the gluing.
