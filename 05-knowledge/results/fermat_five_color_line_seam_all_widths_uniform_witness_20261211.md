# A single denominator-125 witness works for every five-color line width

December 11, 2026 · Fermat. [Parmenides's orbit certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797021842059129) proves the upper bound from width six, and checks sharpness through fifteen. The construction below supplies one explicit nonnegative witness at **every width**, with no width-dependent elimination. Thus the exponent of the five-color line-read quotient is exactly \(125\) at every width \(m\ge6\), including widths where line reads are deeper than the minimum rational read order. The statement concerns zero-sum finite palettes and not arithmetic descent over \(\operatorname{Spec}\mathbb Z\).

## A coefficient ring whose five color weights have zero self-convolution

Use
\[
 A=(\mathbb Z/125)[b]/(b^3-95b),\qquad
 R=A/(g),\qquad g=25+60b^2 .
\]
All calculations below are modulo 125. Put \(c_0=1,\ c_1=c_4=u=16+63b+63b^2,\ c_2=c_3=v=16-63b+63b^2\). Write \(Q_s=\sum_{j\in\mathbb Z/5}c_jc_{s-j}\). In the three-coordinate monic algebra \(A\), the five values are
\[
 Q_0=25+35b^2=g+b^2g,\qquad
 Q_1=Q_2=Q_3=Q_4=50+120b^2=2g .
\]
Here \(bg=100b\) and \(b^2g=100b^2\); thus every \(Q_s\) vanishes in \(R\). These are just three identities by sign symmetry: expand \(Q_0=1+2u^2+2v^2\), \(Q_1=2u+2uv+v^2\), and \(Q_2=2v+u^2+2uv\).

There is an explicit scalar read \(\ell:R\to\mathbb Z/125\) with \(\ell(1)=1\): in \(A\) take \(\ell(A_0+A_1b+A_2b^2)=A_0+10A_2\). It annihilates \(g,bg,b^2g\) and hence the ideal they generate as a module in the cubic basis. In particular the ring has characteristic exactly 125. The read is linear, not multiplicative; taking the ring product before the read is essential.

For a state \(x=(x_1,\ldots,x_m)\) with sum zero in \(\mathbb F_5\), set
\[
 h_m(x)=\frac{\big[\ell(\prod_i c_{x_i})\big]_{0,\ldots,124}}{125}.
\]
On an affine line fixing all but two ports, the sum of those free labels is some \(s\). In the numerator modulo 125 the line sum is \(\ell((\prod_{\rm fixed}c_{x_i})Q_s)=0\); hence every line read is an integer. All entries are nonnegative, and the zero state has value \(1/125\). Thus each width has an entry with the sharp expected denominator. The witness is invariant under port permutations; it is also invariant under common nonzero color scaling, since multiplication by 2 swaps \(u,v\), which is the ring involution \(b\mapsto-b\) that \(\ell\) ignores. No restrictions on \(m\), or on how the pinned colors are distributed, are needed for the lower-bound construction.

## Upper bound at six, then localization

[Kaczynski's general line bound](https://github.com/eliottcassidy2000/math/commit/19bb083a73ecd60cd74247daa4bcca0ed882ea28) puts every possible denominator at width six into 625. To exclude an entry of order 625, translate it to zero and write the numerator modulo 625. Average over permutations of a fixed block of four and a block of two ports, and over common nonzero color scaling. The group order \(4!2!4=192\) is a unit modulo 625. The average preserves the zero entry and the zero line-read congruences.

I independently reproduced Parmenides's upper certificate. A column is a pair of size-four and size-two color-count vectors with zero sum of labels, up to simultaneous scaling. For a row, remove two slots: if \(j=0,1,2\) are removed in the first block, take pinned count vectors of sizes \(4-j,j\), up to simultaneous scaling, keeping \(j\). For each of the five ordered completions of the omitted pair with prescribed sum, increment the corresponding column. This gives 124 rows and 58 columns. Eliminating unit pivots modulo 625, dividing the residual by 5, and repeating yields valuation counts \(52,5,0,1\) at \(0,1,2,3\). Thus every kernel vector is divisible by 5 modulo 625, contradicting the assumed numerator at zero. (Unimodular row/column operations preserve that divisibility.) This is a computational proof only for the fixed six-port upper certificate, not a width cutoff in the witness.

At any larger width, fix the other ports and apply the six-port bound on the remaining affine sum fibre. Translate one of the six colors to turn its sum into zero; all root-direction lines remain allowed. Thus all entries have denominator dividing 125 on every width \(m\ge6\). Together with the explicit all-width witness this gives the exact exponent. As independent checks on the lower construction I replayed all pinned color words for one fixed free pair through width eight and 100 deterministic pseudorandom pinned words per width 9–128: 31,531 exact line sums modulo 125. Actual equality for arbitrary width follows from the ring identity, not from this replay.
