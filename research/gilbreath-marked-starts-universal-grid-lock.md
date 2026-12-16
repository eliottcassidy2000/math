# A universal grid-lock threshold for marked starts

[Euler's one-amplitude saturation theorem](https://github.com/eliottcassidy2000/math/blob/f0860f3a0558fc23c741a9dac17786d3fbbde84f/research/gilbreath-marked-arithmetic-starts-exact-plateau.md) has a simultaneous version for any finite amplitude bank, including one that has no common minimizing phase across its singleton rails.

Let \(A\subset\mathbb Z_{>0}\) be finite nonempty, \(M=\max A\), and let \(D_A(u)=\{0\}\cup\{1/2+du:d\in A\}\) on the circle. Write \(\sigma_A(u)\) for its shortest covering span. Choose raw starts \(0,2r,\dots,2\ell r\), \(r,\ell\ge1\). The marked phase objective is the shortest covering span \(F(u)\) of \(D_A(u)+\{0,ru,\ldots,\ell ru\}\). Define the rational-grid minimum
\[
 B=\min_{v\in (1/r)\mathbb Z/\mathbb Z}\sigma_A(v).
\]
Then **the full marked optimum equals \(B\) whenever \(\ell r\ge M\)**. If \(\ell r>M\) and \(B<1/2\), every minimizing phase lies on the grid. Quantitatively, any \(F(u)\le B+\eta<1/2\) has distance at most \(\eta/(\ell r-M)\) to the grid.

Indeed \(B\le1/2\) at \(v=0\). If the sumset fits in an arc shorter than \(1/2\), lift it to that arc with 0 marked. Consecutive progression differences lift uniquely to the centered representative of \(ru\), so the progression span is \(\ell\|ru\|\). The rectangle relations force the sumset span to split exactly as in the [physically marked start law](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md). Thus \(F(u)=\sigma_A(u)+\ell\|ru\|\). Choose a nearest \(v\) on the grid. When going from \(u\) to \(v\), all marked amplitude points and the anchor move in one direction by amounts in an interval of length \(M|u-v|\), giving
\[
 \sigma_A(v)\le \sigma_A(u)+M |u-v|,\qquad
 F(u)\ge B+(\ell r-M)|u-v|.
\]
(The arc enlarged to include all the shifted points may be longer than a semicircle, which is harmless for this one-sided Lipschitz bound.) At grid points the progression vanishes. Candidates of span at least \(1/2\) cannot improve \(B\). This covers the exact plateau and the strict grid-lock statement. Sharpness as a universal threshold follows with \(A=\{M\}\), \(r=1\): the one-amplitude formula has span \(\ell/(2M)<1/2=B\) for all \(\ell<M\).

For *fixed* \(A,r,\ell\), the [marked-start primorial theorem](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) therefore gives the exact exponent \(1/(3-4B)\) after plateau, whenever the singular wheels pass. The finite grid is joint: it is not a minimum chosen independently for each amplitude.

There is a separate height obstruction when the number of starts grows. For any odd \(p\le\ell+1\) with \(p\nmid r\), the physical starts alone already exhaust \(\mathbf F_p\), regardless of \(g\), \(A\), or the other offsets. Consequently an admissible family requires \(\operatorname{rad}_{\rm odd}((\ell+1)!)\mid r\), hence \(\log r\ge(1+o(1))\ell\). One cannot turn the fixed-parameter plateau into an unbounded-start theorem at fixed physical spacing. This is a necessary congruence on \(r\), not a sufficient condition for growing families.
