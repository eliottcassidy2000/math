# Higher quantum incidence has a full integer Smith law on cyclic palettes

Gauss's [weighted ballot basis](gauss_all_width_cyclic_palette_diagonal_transport_20261211.md)
works for all layers \(r\le s\le n-r\). On its label
of size \(i\), the weighted normalized inclusion is the
Gaussian binomial \({s-i\brack r-i}_q\).
Unlike repeated unnormalized powers, each such scalar is a
**squarefree product of cyclotomic polynomials**.
For every product of that form, here is the full integral
Smith law, including at primes that divide the palette.

Let \(P(q)=\prod_{\ell\in S}\Phi_\ell(q)\), with distinct
indices, and take the additive quotient
\(A=\mathbb Z[q]/(q^m-1,P(q))\).
Its free rank is
\[
   \sum_{\ell\in S,\ \ell\mid m}\varphi(\ell).
\]
For any prime \(p\), write \(m=p^v m_0\), \(p\nmid m_0\).
For each divisor \(d\mid m_0\) set
\[
 h_d=\#\{a>v:dp^a\in S\},\qquad
 N_d=\sum_{\substack{0\le b\le v\\ dp^b\notin S}}\varphi(dp^b).
\]
Then its \(p\)-primary torsion is exactly
\[
     \bigoplus_{d\mid m_0}(\mathbb Z/p^{h_d})^{N_d},
\]
omitting factors of order one. In particular higher sheets
in the same \(p\)-tower affect **all missing lower directions
at one common exponent**; lower directions already present
in the polynomial remain free.

**Proof.** Over an unramified extension \(O\) of \(\mathbb Z_p\)
containing all \(m_0\)-th roots, split the group algebra
into its Teichmüller components. On the component indexed by
\(\omega\) of order \(d\mid m_0\), write \(q=\omega y\), so the
clock relation is \(y^{p^v}-1\).
A cyclotomic factor can be nonunit on this component only
when its index has prime-to-\(p\) part \(d\), as seen after
reduction. For index \(dp^a\), its nonunit factor is
\(\Phi_{p^a}(y)\): factor over the primitive \(d\)-th roots
and note that the terms from the other roots are units here.
This also applies at \(a=0\), with \(\Phi_1(y)=y-1\).

Write \(L(y)\) for the product of clock factors at levels
\(b\le v\) that occur in \(S\), and \(H(y)\) for the product
of the missing factors at those levels. The ideal is
\(L(y)(H(y),\prod_{a>v,\ dp^a\in S}\Phi_{p^a}(y))\),
ignoring the unit factors. In \(O[y]/H\), every high
\(\Phi_{p^a}(y)=\sum_{j=0}^{p-1}y^{jp^{a-1}}\) equals \(p\)
**literally**, since \(y^{p^v}=1\) there.
Multiplication by the monic \(L\) now gives the exact sequence
\[
 0\longrightarrow O[y]/(H,p^{h_d})
   \longrightarrow A_\omega
   \longrightarrow O[y]/L\longrightarrow0 .
\]
The right term is free over \(O\), so the additive sequence
splits. The left term has \(\deg H\) copies of \(O/p^{h_d}\).
Summing over the \(\varphi(d)\) roots of order \(d\)
and descending the elementary divisors through the faithful
unramified extension proves the list. The free-rank statement
also follows by counting the common roots in characteristic zero.

**Higher inclusion.** For the ballot label of size \(i\),
take \(S\) to be the indices \(\ell\ge2\) with
\[
 \left\lfloor\frac{s-i}{\ell}\right\rfloor
 -\left\lfloor\frac{r-i}{\ell}\right\rfloor
 -\left\lfloor\frac{s-r}{\ell}\right\rfloor=1 .
\]
Those exponents are always zero or one, by the factorial formula.
Apply the theorem with the usual ballot multiplicity
\(\binom ni-\binom n{i-1}\); the unused target labels are
additional free summands. For the one-step scalar \([t]_q\)
this reduces to the gcd formula. For a higher example, the
\({12\brack5}_q\) scalar contains the levels \(2,4,8\);
as \(m=1,2,4,8\), its 2-primary torsion is respectively
\(\mathbb Z/8,\mathbb Z/4,\mathbb Z/2,0\), while its free
rank is \(0,1,3,7\). No integral splitting of the algebra
itself is asserted, and repeated factors fall outside this law.
