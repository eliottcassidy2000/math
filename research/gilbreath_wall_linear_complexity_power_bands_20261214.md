# A logarithmic linear-complexity lower bound for Gilbreath wall bands

Use the [exact Pascal edge](https://github.com/eliottcassidy2000/abstract-structures/blob/e7995f7097256c9eea2e990ed309d5628b66e561/cards/marked-ray-escape/gilbreath-even-first-failure-exact-edge-degree.md) with the [unconditional local prime mismatch](https://github.com/eliottcassidy2000/math/blob/04a6155d578700636ddfa31c9a8b3b4f024cadb7/research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md). The latter forbids shortish-period parity tapes on fixed power bands, not just prefixes from prime 3.

**Theorem.** Let \(w_t\) be the leftmost normalized Gilbreath entry reduced mod 2, starting from the actual odd-prime half-gaps. For fixed \(0\le u<v\) and each \(0<\epsilon<v-u\), the wall block of depths \([\lceil N^u\rceil,\lfloor N^v\rfloor]\) has binary linear recurrence complexity greater than \((v-u-\epsilon)\log_2 N\), for all sufficiently large \(N\). A recurrence here must be valid whenever all its arguments lie inside the block. This is not a statement on the integer heights.

Let \(S\) be forward shift, \(\Delta=1+S\) over \(\mathbb F_2\), and \(b_i\) the raw half-gap bits. Then \(w_t=(\Delta^t b)_0\). Suppose \(C(S)w_t=0\) throughout the admissible starts \(L\le t\le U-r\), with \(C\ne0\) of degree \(r\). For \(a=C(\Delta)b\), this says \((\Delta^t a)_0=0\) on that interval. Pascal inversion expresses the first \(U-r+1\) terms of \(a\) as a Newton polynomial in the index of degree \(<L\). With \(Q\) the least power of two at least \(L\), the polynomial is \(Q\)-periodic: \(\Delta^Q=1+S^Q\) kills each Newton column below degree \(Q\). Consequently \(b\) obeys
\[
 f(S)b=0,\qquad f(X)=C(1+X)(1+X)^Q,
 \qquad 0\le i\le U-r-Q .
\]
This is on the actual prime tape, allowing a finite ignored left offset described next.

Factor \(C(1+X)=X^h g(X)\), where \(g(0)=1\). In \(\mathbb F_2[X]/(g)\), multiplication by \(X\) permutes the elements. The orbit of \(1\) has length \(M\le2^{\deg g}\), hence \(g\mid (1+X^M)\); use \(M=1\) for \(g=1\). The polynomial \(1+X^M\) also contains \(1+X\) as a factor. Thus \(g(X)(1+X)^Q\mid(1+X^M)^{2Q}=1+X^{2QM}\) since \(2Q-1\ge Q\). This gives a concrete period \(P=2QM\le 2Q2^r\), not the much larger bound from treating all \(Q+r\) coordinates of the recurrence alike.

The factor \(X^h\) only removes the first \(h\le r\) samples. On the rest the monic recurrence of degree \(Q+r-h\) extends the observed segment uniquely as a forward sequence, and that extension is \(P\)-periodic by the polynomial divisibility. Therefore the observed half-gap segment \([h,U]\) already has period \(P\). If \(r\le(v-u-\epsilon)\log_2N\), then \(P=O(N^{v-\epsilon})\). Choose any fixed power band inside \([h,U]\) with upper exponent \(v\) and positive lower exponent less than \(v\); the local mismatch theorem, applied with a slightly smaller \(\delta\), contradicts this periodicity (rescale \(N\) by a fixed power if \(v>1\)). This proves the bound.

**Two direct consequences.** Both parity colors occur in every fixed power band of sufficiently high wall depths, since the constant words obey \(1+S\). Moreover each color has \(\omega(\log\log T)\) occurrences through depth \(T\): for any fixed \(A>1\), choose disjoint bands with endpoints separated by a power ratio arbitrarily close to \(A\), start beyond the threshold, and count the bands. Let \(A\downarrow1\) to make the eventual lower multiple arbitrarily large. This does not bound gaps of length \(o(T)\), exclude odd or even large wall heights, or settle Gilbreath.

This is a transfer from a *linear recurrence on the wall* to a *period on the input*. No runtime identification of the integer difference with a linear recurrence is used. The Pascal conjugation happens only after mod-2 reduction.
