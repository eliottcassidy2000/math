# Odd-radix phase floors are complements of the full ceiling spectrum

The [even-radix high-strip duality](https://github.com/eliottcassidy2000/math/blob/ee1765ab826e008831292cf82d4cbb19b3cb7294/research/erdos-935-diamond-even-radix-high-strip-duality.md) has a different odd-radix counterpart. Put \(D_n(\theta)=2\|b^n\theta\|\). In odd radix, at **every** depth,
\[
 D_n(\theta+1/2)=1-D_n(\theta).
\]
Indeed multiplication by an odd number preserves the antipodal half-translate modulo one, and \(2\|x+1/2\|=1-2\|x\|\). In even radix the half-translate is instead erased after the first step. This proves a global, exact spectrum reflection for odd radix: floor–ceiling pairs \((L,U)\) go to \((1-U,1-L)\), with the same periodicity or aperiodicity. Finite wrapped-grid matching identifies this with label disagreement at each positive depth in the [wrapped readout](https://github.com/eliottcassidy2000/math/blob/e81d16b677ca96058aa52748199c69ac2085e63b/research/hardy-erdos935-wrapped-binary-default-phase.md).

In particular [the first three positive ceiling gaps](https://github.com/eliottcassidy2000/math/blob/fc14e194f695f70f6e657f5a31c1acada1e37504/research/heraclitus-erdos935-diamond-wrapped-phase-third-gap.md) give the three greatest floor values below one in every odd radix:
\[
 1-\frac{2}{b+1},\qquad
 1-\frac{2b}{b^2+1},\qquad
 1-\frac{2(b^3-b+1)}{b^4+1}.
\]
In ternary these are \(1/2,2/5,16/41\). Every further established ceiling gap transfers without building a new survivor graph.

There is also a within-orbit identity on the upper strip. If \(L\ge 1-2/b\) and the tail is not fixed at one, then \(U+bL=b-1\). By reflection it suffices to show \(\ell+bu=2\) in the low strip \(u\le2/b\) excluding eventual zero. If \(u=2/b\), continuity of the folded update \(T_b(x)=\operatorname{dist}(bx,2\mathbf Z)\) gives \(\ell=0\). Otherwise the tail lies in the two first branches \(T_b(x)=bx\) up to \(1/b\) and \(T_b(x)=2-bx\) from there to \(2/b\). A positive rising run must next hit the descending branch. Between descending-branch visits its first image is the minimum (later rising steps increase), and the limsup is seen at descending visits. Thus the image of the limsup is the liminf. The complement flips which extremum gets the multiplier \(b\).

## Two distinct involutions in the front price

The antipodal symmetry above acts on the phase coordinate \(\alpha=\{b^n\theta\}\) by addition of a half. A separate involution acts by reflection \(\alpha\mapsto1-\alpha\) on nonzero phases; it changes the sign of \(d=\alpha-1/2\). For the [normalized cubic front regret](https://github.com/eliottcassidy2000/abstract-structures/blob/bf6bd5d8b6214902622808d7d3b52293d5689f23/abstract-concepts/erdos935-wrapped-register-front-cubic-ergodic-optimum.md), \(G(\alpha)=4\alpha^3-3\alpha+1=6d^2+4d^3\). The phase-reflected pair has average regret \(6d^2\) and difference \(8d^3\), exactly. Since this is reflection, not the half-translate, it applies in every radix. This isolates a genuine signed price which label disagreement alone cannot read. The right-tail price is separate.

Archive cues: [the alternation in the Mondrian ladder](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) suggests testing which phase operations persist as size grows; [the Fibonacci divisor clock](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) separates a period read from its lifted action; [the marked Toda seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md) motivates distinguishing the two involutions rather than keeping only their unsigned outputs. None are inputs to the identities.
