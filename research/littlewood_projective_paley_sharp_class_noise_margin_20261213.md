# A sharp noise margin for the projective Paley class board

[Quadratic class readout](https://github.com/eliottcassidy2000/math/blob/4b4c9f68339961a2014a34dd95ac030b55911f9e/research/littlewood_projective_paley_full_class_quadratic_register_20261212.md) tells us that distinct conjugacy classes give distinct lifted boards. The [coefficient-conditioning theorem](https://github.com/eliottcassidy2000/translations/commit/9fc616b96628ffc045ce86edf8abd4256ef51e34) prices a single requested class function. There is also a sharp geometric answer for recovering the class itself.

Let $q\equiv3\bmod4$, $q\ge11$. In the projective Paley frame for $G=\mathrm{PSL}_2(q)$, let $U(g)=M_g\otimes M_g$, and average it under conjugation by $U(G)$ to get a board $Z_g$. In the Hilbert–Schmidt norm the **minimum distance between different class boards** is
\[
 \min_{[g]\ne[h]}\|Z_g-Z_h\|_{\rm HS}
   =\sqrt{\frac{2(q-1)}{q+1}}.
\]
Every pair of distinct split semisimple classes attains the minimum, and no other pairs do. In particular it is $\sqrt{5/3}$ for the full projective frame with $q=11$. Nearest-board decoding after averaging is guaranteed under adversarial Hilbert–Schmidt error strictly below half this distance; the midpoint between two closest boards makes this radius sharp for the averaged data. This is not a sharp statement about noise on the original signed matrix before tensoring.

## Proof

For an irreducible character $\chi$ let $d_\chi$ and $m_\chi$ be its dimension and multiplicity in $U$. By Schur averaging, the $\chi$-block of $Z_g$ is $(\chi(g)/d_\chi)I$ on its $m_\chi$ copies. Thus
\[
 \|Z_g-Z_h\|_{\rm HS}^2
 =\sum_\chi\frac{m_\chi}{d_\chi}|\chi(g)-\chi(h)|^2 .
\]
The tensor-square multiplicities from the split torus and the diagonal orbit give ratios $2,4/q,2/(q+1),2/(q-1),2/(q-1)$ for the trivial, Steinberg, principal, cuspidal and half-degree cuspidal families respectively. The trivial difference vanishes. For different conjugacy classes, character-column orthogonality gives
\[
 \sum_\chi|\chi(g)-\chi(h)|^2=|C_G(g)|+|C_G(h)|.
\]
The least nontrivial ratio is $2/(q+1)$. The least centralizer order is $(q-1)/2$, occurring exactly on the nonidentity split classes: a regular split element has a split torus centralizer, ordinary nonsplit elements have order $(q+1)/2$ centralizers (twice that for the projective involution), and a nonidentity unipotent has centralizer order $q$. This proves the distance lower bound.

There are at least two distinct split classes because a split torus has odd order $(q-1)/2\ge5$, and split classes fuse its nonidentity elements only by inversion. On two such classes the trivial and Steinberg characters agree, and the cuspidal and half-degree characters vanish on both. Only principal characters vary, all with the minimum ratio. Both inequalities are equalities, proving the characterization of closest pairs.

Finally, conjugation averaging is an orthogonal projection, so it cannot amplify any error supplied in the lifted board. The triangle inequality gives the stated decoding guarantee and the midpoint gives the worst-case ambiguity. As a different normalization, scaling the $\chi$-blocks by $\sqrt{d_\chi/m_\chi}$ makes the class boards orthogonal, with squared norms exactly their centralizer orders; this is character-column orthogonality written as a change of coordinates on the squared frame.
