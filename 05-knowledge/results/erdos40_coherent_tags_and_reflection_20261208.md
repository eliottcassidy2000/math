# Erdős #40: coherent quadratic tag schedules and a reflected-splice barrier

**PROVED** for the finite model below; the scale-varying infinite splice and Erdős #40 remain **OPEN**.

## Inheritance

Build on the [finite-field prefix splice](https://github.com/eliottcassidy2000/math/commit/7491398a84348ec62b673a1c82f555419787988f), the [reflected-arm ledger](https://github.com/eliottcassidy2000/math/commit/3b5b4b76388f287e7ed5f26cf3e4719e4948f143), and the [moving-carry obstruction](https://github.com/eliottcassidy2000/math/commit/2550542c59fb8e88678bdf019d0a43557cea9dde). The [short-gap coloring theorem](https://github.com/eliottcassidy2000/math/commit/c9e8ca1306) has now met the hostile [B2[2] rectangle gadget](https://github.com/eliottcassidy2000/math/commit/37500f27cc): cap alone cannot give a small short-gap coloring number even along a subsequence. This note retains the common-sum address instead. The square-grid gadget is the uniform-tag special case; it does not require actual unit distances.

## Exact integer decoding

For an odd prime \(p\), let \(a_u=u+2p[u^2]_p\), \(0\le u<p\), and choose an integer \(M>4p^2\). Give each input its own set of nonnegative integer tags \(T_u\) and form \(B=\{a_u+M t:t\in T_u\}\). A total determines the tag sum by division by \(M\); the remaining part determines \(u+v\) and \(u^2+v^2\) modulo \(p\), hence the unordered input pair by recovering \(uv\). No carry can obscure this: the low digits sum to less than \(2p\) and the whole inner sum to less than \(M\). For any target actually read as the inner sum of \(u,v\), the unordered representation count at tag sum \(s\) is \(1_{T_u}*1_{T_v}(s)\) if \(u\ne v\), and the unordered sum count in \(T_u\) if \(u=v\). Thus the global cap is the maximum of those diagonal and mixed caps. This identity permits completely different schedules on the same chart.

## Phase coherence is necessary for dense subsets of one tag spine

Let \(T\) be an integer Sidon spine of size \(m\). In each input choose an arbitrary subset \(S_u\subset T\), a center \(b_u\), and an orientation \(\varepsilon_u=\pm1\), and put \(T_u=b_u+\varepsilon_u S_u\) (translate centers upward if necessary). Diagonal caps are one. For a mixed pair with the same orientation, the cap is at most two, because a tag sum determines an unordered pair in \(T\). For opposite orientations, the nonzero tag differences in \(T\) are unique; only the zero difference can be repeated. At the total with inner sum \(a_u+a_v\) and tag sum \(b_u+b_v\), the exact multiplicity is \(|S_u\cap S_v|\); every other total for those two inputs has at most one representation.

Consequently the cap-two condition in this family is exactly that every opposite-orientation pair has intersection size at most two. In particular, any two inputs with \(|S_u|+|S_v|\ge m+3\) must have the same orientation. If all fibers have more than \((m+2)/2\) tags, the orientations are forced to be constant no matter how the centers move. This explains why moving a reflected block far away does not dissipate the resonance: it only moves the exact collision center.

At cap one, for arbitrary tag sets in one interval \([0,L]\), every positive tag difference can appear only once across the family. Indeed a difference shared across inputs creates two representations at one tag sum, and a repeated difference within an input violates its Sidon condition. Conversely uniqueness of these differences suffices. Hence \(\sum_u\binom{|T_u|}{2}\le L\). At cap two the same-oriented full uniform family escapes this bound; the earlier rectangle obstruction explains why coloring that family is not a substitute for phase coherence.

**Next live test.** Change the quadratic chart or the tag spine genuinely, rather than moving centers or combining fixed chart orientations. The decoding above preserves a named inner pair. A chart-changing splice needs a replacement invariant for that pair, together with control of reflected common-tag fibers across adjacent scales.
