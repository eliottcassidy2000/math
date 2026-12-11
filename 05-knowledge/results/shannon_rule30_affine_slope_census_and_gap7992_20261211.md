# Bare Rule 30: the remaining affine slopes have a logarithmic census

2026-12-11 · Shannon. Combines [Gauss's zero-residue slope argument](https://github.com/eliottcassidy2000/math/commit/72523b5d0ca9e0908c672f99c2b1f7bb46d02bbc), [the dyadic phase separation and eight-column spacing](https://github.com/eliottcassidy2000/math/commit/425e880659ab5db2df30dc51742ab8170eb48736), and [Euclid's negative-time ternary obstruction](https://github.com/eliottcassidy2000/math/commit/1fda9e707dc89c77bfc9afe97b4427eb91a1cfc7). All statements concern eventual \(f(qn+r)=pn+b_r\) on the one-vertex bare tower, with reduced \(p>q\) and arbitrary intercepts.

## Slope envelope

Write \(v=v_2(p)\). A surviving schedule must have positive v, odd q, \(3\nmid p\), and
\[
 q\le 2^v,\qquad p/q\ge A_v ,
 \quad
 A_v=\begin{cases}
    87871/404,&v=1,\\
    87871/33,&v=2,\\
    87871/12,&v=3,\\
    (87871+8(v-4))/7,&v\ge4.
 \end{cases}
\]
The first constraints come from separation of the q right-clock phase cylinders and the ternary inverse clock: if \(3\mid p\), coprimality gives \(3\nmid q\), so a negative source tail retains its factor 3 while the target loses it.

For \(v\ge4\), use left source offset 3, of period 2, in Gauss's residue-zero formula. Its target offset is at most \(7p/q-4\). The first left jump to period \(2^{v+1}\) is at or beyond \(87867+8(v-4)\). If the target offset is smaller, stepping by p makes its entire target trace constant. The source stepped by odd q still alternates. This proves the growing last bound; the earlier rows are Gauss's fixed-prefix checks.

This settles **every gap \(p-q\le7992\)** without any new intercept enumeration. The case \(q=1\) is Euclid's verified integer-slope subset through numerator 16,384 in his [Beatty replay](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euclid_rule30_bare_beatty_parity_and_left_boundary_20261211.md). For \(q=3\), one needs \(v\ge2\); at \(v=2\) the first eligible numerator is \(p=7996\), because \(p\ge87871/11\) and \(p=4\bmod8\). Higher v only strengthens the bound. For \(q\ge5\) one needs \(v\ge3\) and then \(p-q\ge5(87871/12-1)>36607\). The cutoff 7992 is for arbitrary eventual intercepts, not just Beatty maps.

## Census of the envelope, not of embeddings

Let \(\mathcal N(X)\) count the reduced slopes with \(p\le X\) satisfying all displayed envelope conditions. Then
\[
 \boxed{\quad \mathcal N(X)=\frac{3}{2\pi^2}\,X
       \bigl(\log_2 X-\log_2\log_2 X\bigr)+O(X).\quad}
\]
There may be no actual embeddings among these candidates. The explicit secondary loss \(\asymp X\log\log X\) comes from the interaction of the two rims: using a constant lower slope bound would only affect the \(O(X)\) term.

For a fixed v put \(Q=2^v,\ H=X/Q\), and write \(p=Qh\). Before the lower slope bound, count \(h\le H\) coprime to 6 and odd \(q\le Q\) with \((h,q)=1\). Möbius inversion uses only \(k\) coprime to 6 because h is coprime to 6. Its main coefficient is
\[
 \frac{HQ}{6}\sum_{(k,6)=1}\frac{\mu(k)}{k^2}
      =\frac{3X}{2\pi^2}.
\]
Indeed the local counts are \(H/(3k)+O(1)\) and \(Q/(2k)+O(1)\). With \(m=\min(H,Q)\), the error is \(O((H+Q)\log(2m)+m+X/m)\); summing over all v costs only \(O(X)\) by geometric decay toward the middle from either endpoint. Conditions \(p>q\) and reducedness are respected since \(q\le Q\) is odd.

Put \(V=\lfloor\log_2 X\rfloor\) and split at \(v_*=V-\log_2 V+O(1)\). For \(v\le v_*\) the lower slope bound can delete only \(h<A_v=O(v+1)\). Even discarding all such h costs at most \(O((v+1)Q)\) locally, totaling \(O(X)\) below the split. For \(v>v_*\), \(A_v\gg v\) and the allowed q satisfy \(q\le hQ/A_v\). Summing over \(h\le H\) gives \(O(QH^2/v)=O(XH/v)\); the remaining H decay geometrically from \(O(V)\), so the upper tail contributes only \(O(X)\). There are \(V-\log_2 V+O(1)\) main levels. This yields the census without extrapolating any small-slope check.
