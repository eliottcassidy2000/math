# Adjacent movable-short tests have an exact extremal index

December 11, 2026. [Euler's separated-position exponential law](https://app.slack.com/archives/C0CR5PHT4LR/p1796951747422929) uses a growing stride to avoid dependence. The [fixed-stride covariance bound](slack_seminar_collatz_movable_short_covariance_cutoff_20261211.md) showed the optimal scale for the controlled tests. At that scale the adjacent positions have a nontrivial but explicit first-hit correction: the extremal index is \(1-A^{-2T}\), not exactly one.

Fix one compatible residue class of long counts modulo the constant \(T\), and use adjacent available insertion positions in that class (i.e. spacing exactly \(T\)). Let \(J\asymp\log R\) be their number, using an interval of positions starting at index \(J\) in that class and choosing the constant small enough that the deepest phase modulus is at most \(R^{1/2}\). If \(r\le R\) is uniform in the class, and \(\rho_J\) is the minimum centered ratio over those \(J\) one-short positions, then
\[
 \mathbb P(Jc\,\rho_J>z)\ \longrightarrow\
 \exp(-(1-A^{-2T})z),\qquad c=m/(GA),\quad z\ge0 .
\]
This is a result for this fixed-stride controlled test set, not the optimum over all insertion positions or words.

## A transition formula including low digits

Set \(a=A^{2T}\), \(b=B^{2T}\), so \(1<b<a\) and \((a,b)=1\). At successive available positions normalize the centered coefficient \(e_i\) by its modulus \(M_i=GA^{2j_i+1}\), writing \(X_i=e_i/M_i\). Then \(X_i=c\) times its centered endpoint ratio. The exact coefficient congruence says \(e_{i+k}\equiv b^k e_i\bmod M_i\), with \(M_{i+k}=a^k M_i\). Conditional on the phase digits through step \(i\), each of the \(a^k\) lifts is equally likely:
\[
 X_{i+k}=\frac{D+\{b^k X_i\}}{a^k},
 \qquad D\text{ uniform in }\{0,\ldots,a^k-1\}.
\]
This is exact, not an approximation by independent continuous variables. In particular single-point conditional interval errors are at most \(a^{-k}\).

Let \(v=z/J\), \(I_i={\bf1}_{X_i\le v}\), and let \(E_i\) mark an entry, i.e. \(X_i\le v<X_{i-1}\). For large \(J\), \(v<1/a\) and \(bv<1\). From a hit \(X_i\le v\), the following test is a hit exactly when its new high digit is zero; then it contracts by \(b/a\). Thus
\[
 \mathbb P(E_i\mid\mathcal F_l)
 =\mathbb P(I_i=1\mid\mathcal F_l)
       -a^{-1}\mathbb P(I_{i-1}=1\mid\mathcal F_l)
 =(1-a^{-1})v+O(a^{-(i-1-l)})
\]
for \(l<i-1\). The starting state of the test interval can be taken at exponentially fine mesh by the indicated initial discard.

There cannot be two entries within \(r_J=\lfloor\frac12\log_a(1/v)\rfloor\) steps. If \(X_i,X_{i+k}\le v\) for \(k\le r_J\), then \(b^k X_i<1\) and \(a^kX_{i+k}<1\), so the integer \(D\) in the transition formula is zero. For any intermediate \(u\le k\), write \(a^u X_{i+u}=D_u+b^u X_i\) with \(0\le D_u<a^u\). The congruence at the end gives \(b^{k-u}D_u\equiv0\bmod a^u\), hence \(D_u=0\). All intermediate positions are hits, and the second endpoint is not an entry. For larger separations, joint hit probability, conditional on history sufficiently before the first, is bounded by the first-hit probability times \(v+a^{-k}\).

## Block limit with no uncontrolled independence assumption

Split the \(J\) adjacent tests into blocks of length \(m=\lfloor\sqrt J\rfloor\), separated for the proof by gaps of length \(g=\lceil3\log_a J\rceil+3\). The probability any skipped position hits is \(o(1)\), by the one-point bound and \(O(\sqrt J\log J)\) skipped indices. Conditional on the entire past before a gap, the expected number of entries in the next block is \(m(1-a^{-1})v+O(m a^{-g})\). By the short-return exclusion, only pairs at distance \(>r_J\) contribute to its second factorial moment; their contribution is
\[
 O\bigl(m(v+a^{-g})(mv+a^{-r_J})\bigr)=o(m/J),
\]
uniformly in that past, for fixed \(z>0\). Thus each block, conditional on all previous blocks, has an entry with probability \(m(1-a^{-1})z/J+o(m/J)\). Multiplying the miss probabilities yields \(\exp(-(1-a^{-1})z)\). The initial-hit versus entry distinction has probability \(O(v)+o(1)\); \(z=0\) is immediate. This proves the formula for Haar phase on the single terminal modulus.

Finally the same event for ordinary \(r\le R\) uses only the deepest finite modulus times \(T\), at most \(R^{1/2}\) by construction. Its frequency differs from the uniform phase probability by \(O(R^{-1/2})\); discarding the \(O(\log R)\) small counts where a tested insertion lies beyond \(r\) costs \(o(1)\). Thus the adjacent-test correction is an actual asymptotic law, not just a covariance bound or a separated-sampling approximation.
