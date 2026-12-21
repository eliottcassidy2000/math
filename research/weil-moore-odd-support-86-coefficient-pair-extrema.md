# Moore odd support is at least 86 outside characteristics two and three

**Conditional on a degree-57 diameter-two Moore graph.** Let \(S\ne\varnothing\) be the support of a vector over a field of characteristic \(p\ge5\). Suppose every exterior vertex sees a sum of zero from its support neighbors. Then \(|S|\ge86\). This includes both eigenlegs \(+7,-8\), and does not use an interior eigenvector equation. In characteristic three, every such support of size at most 85 is monochromatic up to sign; the lower bound remains 76. This extends [Lagrange's slot count](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md), [Hardy's 82 and one-pair bound](https://github.com/eliottcassidy2000/math/blob/43d79c5060cf09d193e2df875f0966ed414c7ecc/research/hardy-moore-odd-prime-support-at-least-82.md), and [Fermat's 85](https://github.com/eliottcassidy2000/math/blob/7981b20be5f20fb0e31b14e13886576f296d23e7/research/fermat-moore-odd-eigenleg-support-at-least-85.md). No extremizing support is constructed.

## Exact partners, then a freely oriented cut

Write \(s=|S|\), \(h=s-58\), \(K=57-h=115-s\). Girth five and diameter two send all other support vertices to the 57 neighbor slots of \(v\): each immediate neighbor is sent to itself, and every other mark to its unique common neighbor with \(v\). Every slot is nonempty, an exterior slot by the zero-sum equation there. Let \(d(v)\) be the support degree, \(t(v)\) the number of exterior slots with only one receipt, and \(E(v)=\sum_{w\sim v,\ w\in S}(d(w)-1)\) the exact interior excess. Then
\[
 t(v)\ge K-d(v)+E(v).
\]
A single-receipt exterior slot matches \(v\) with a vertex of exactly its negative coefficient in the field. Write \(c(v)\) for the number of such negative-coefficient vertices, and \(M=\max_b|\{v:x_v=b\}|\) over the used coefficients. In particular \(t(v)\le c(v)\le M\). Hence each support neighbor \(w\) of \(v\) satisfies
\[
 d(w)\ge K-c(w)+E(w)\ge K-M+d(v)-1.
\]
If \(d(v)\ge M-K+3\), all support neighbors have \(d(w)\ge2\), so \(E(v)\ge d(v)\) and \(c(v)\ge K\). Consequently every vertex with \(c(v)<K\) has \(d(v)\le M-K+2\), and then \(c(v)\ge 2K-M-2\). This is the local inequality that keeps the actual negative partner, rather than replacing it by every mark on the opposite shore.

Now orient *every* residue pair \(\{b,-b\}\) with its more populated coefficient class on the large shore (ties arbitrary). Missing negative classes count as size zero. Let \(k\) be the total of the smaller classes. For \(v\) on the large shore, the \(t(v)\) single-receipt partners and its immediate opposite-shore neighbors are distinct members of the small shore. Thus its same-shore degree \(d_0(v)\ge K-k+E(v)\). At a minimum same-shore degree \(\delta\), its \(\delta\) same-shore neighbors alone cost at least \(\delta(\delta-1)\), giving \(K-k\le2\delta-\delta^2\le1\). In particular \(s\ge76\) and \(k\ge K-1\).

Assume \(s\le85\) and at least two residue pairs are used. Let \(m\) be the globally smallest class size among those pairs, including a zero class when its opposite occurs. Since there are at least four classes and \(s/4<K\), we have \(m<K\), and the opposite of a size-\(m\) class is nonempty. At any vertex of that opposite class \(c(v)=m\), so \(M+m\ge2K-2\). The large shore contains the global size-\(M\) class and another pair's larger class, of size at least \(m\). Therefore
\[
 s\ge k+M+m\ge 3K-3
 \quad\Longrightarrow\quad 4s\ge342.
\]
That is impossible at \(s\le85\). The obstruction to multiple pairs uses only odd characteristic, not an assumption on three-input sums.

## Closing the last one-pair possibility

With just one pair \(\{b,-b\}\) and \(p\ne2,3\), an exterior slot cannot have three total support neighbors: their sum would be one of \(\pm b,\pm3b\). Thus each nonsingle exterior slot consumes at least two excess receipts. The count improves to \(t(v)\ge57-d(v)-(h-E(v))/2\), hence at a minimum large-shore degree
\[
 57-h/2-k\le\delta-\delta(\delta-1)/2\le1.
\]
At \(s\le85\), \(h\le27\) and \(k\le42\), so the left side is at least \(3/2\). Retaining the odd support floor \(\lfloor s/2\rfloor\) matters at 85.

**Structure kept.** This is an extremal coefficient-pair obstruction, not a statement about the size of a real eigenspace or a mod-9 lift. The [two orthogonal legs](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md) use a denominator five in the equality plane. Here the off-support equation is common to both legs and still works in characteristic five, where their eigenvalues coincide. The [binary half-address repair](https://github.com/eliottcassidy2000/math/blob/b57f09e2b377c59d160473b20e33d8d4333ab6dc/research/moore-half-address-positive-30-repair-obstruction.md) spends even-site repairs instead. The local/global combination is analogous to the [offset-chart result](https://github.com/eliottcassidy2000/math/blob/16d0f07c67353849b7bf83fe765e3a2269c9f9ea/research/euler-two-half-charts-k4-erasure.md) only in its bookkeeping: keep the named local matches before coarsening to shores. It is not a decoding or repair theorem.
