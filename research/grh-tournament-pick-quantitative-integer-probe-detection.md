# Quantitative detection of negative GRH directions from integer probes

[Hardy's exact integer Pick index](https://github.com/eliottcassidy2000/math/blob/1c721b81dd67bb775b6420ee6a88d687e0d942ef/research/grh-tournament-pick-exact-negative-index-integer-probes.md) uses density of probe vectors in a signed \(\ell^2\) space. Here is an explicit finite-product approximation estimate for an individual residue coordinate. On consecutive integer probes it gives a stretched-exponential projection estimate, without changing where the arithmetic is sampled. The constants depend on zero data; this is not an arithmetic upper bound on the index.

Use the centered completion \(F\) of the preceding note: zeros \(\alpha\) lie in \(|\Re\alpha|\le\sigma\), counting multiplicity is \(O((R+2)\log(R+2))\); \(\alpha^*=-\overline\alpha\) with equal multiplicity. Write \(v(z)_\alpha=\sqrt{m_\alpha}/(z-\alpha)\) indexed by **distinct** zeros, and \(\mathcal V_N=\operatorname{span}\{v(x_j):1\le j\le N\}\) for distinct real probes \(x_j>\sigma\). Choose \(B\ge\sigma+2\). The half-plane Blaschke product \(P_B\) in \(\Re z>-B\) has a simple zero at every distinct \(\alpha\). In absolute value its factor at \(\alpha\) is
\[
\left|\frac{z-\alpha}{z+\bar\alpha+2B}\right|.
\]
Convergence follows since the zeros are in a bounded vertical strip and \(\sum_\alpha(1+|\alpha|^2)^{-1}<\infty\). The exact projection estimate is
\[
\boxed{\quad
\operatorname{dist}(e_a,\mathcal V_N)
\le
\frac{C\,|a+2B+2|^2}{\sqrt{m_a}\,|P_B'(a)|}
\prod_{j=1}^N\left|\frac{a-x_j}{a+x_j+2B}\right|,
\quad}
\]
with \(C\) depending on the counting bound, uniform in \(B\ge\sigma+2\). In particular the multiplicity enters through the size of the residue, not the dimension of the target.

## Proof

For \(h\in\mathcal V_N^\perp\), \(\|h\|_2\le1\), consider \(q_h(z)=\sum_\alpha\overline{h_\alpha}\sqrt{m_\alpha}/(z-\alpha)\). The \(\ell^2\) estimate gives a meromorphic function with the indicated residues, as in the preceding note. Multiplying by \(P_B\) cancels all poles. More importantly the \(\alpha\)-th term can use its *own* Blaschke factor, while the remaining product has absolute value at most one. Thus
\[
|P_B(z)q_h(z)|^2 \le \sum_\alpha \frac{m_\alpha}{|z+\bar\alpha+2B|^2}.
\]
The right-hand side is \(O((1+|z|+B)\log(2+|z|+B))\): inside \(|\alpha|\le2(|z|+2B+1)\) use \(|z+\bar\alpha+2B|\ge B-\sigma\ge2\); outside use denominator \(\ge|\alpha|/2\) and the inverse-square tail. Therefore \(P_B q_h/(z+2B+2)^2\) has uniform \(H^\infty\) bound \(C\), since \(|z+2B+2|\gg |z|+B+1\) in the chosen half-plane. It vanishes at \(x_1,\ldots,x_N\). Dividing out the finite inner product for these zeros preserves the bound, by the disk maximum principle (or finite repeated Schwarz lemma). Evaluate at \(z=a\). The numerator there equals \(P_B'(a)\sqrt{m_a}\overline{h_a}\). Take the supremum over the unit ball of \(\mathcal V_N^\perp\) to obtain the boxed inequality.

The constant factor at a target can be expressed without any choice of Blaschke phases:
\[
|P_B'(a)|=\frac1{2(\Re a+B)}
   \prod_{\alpha\ne a}\left|\frac{a-\alpha}{a+\bar\alpha+2B}\right|.
\]
This retains a separate mark for close zero collisions and a globally bounded tail. For a fixed \(B\) and consecutive probes \(x_j=x_0+j-1\), the finite product in the boxed estimate is \(O_{a,B,x_0}(N^{-2(\Re a+B)})\), by taking logarithms; hence any fixed inverse power is available by choosing \(B\) before \(N\).

## Letting the comparison shore move

For fixed \(a\) and \(B\to\infty\),
\[
-\log|P_B'(a)|=O_a(B\log(B+2)).
\]
To see this, split at \(|a-\alpha|=C_0B\) for a large absolute constant \(C_0\). Inside, the denominator is at most \(C_1B\). The sum of \(\log(C_1B/|a-\alpha|)\) is \(O_a(B\log B)\) by layer integration of the counting bound and isolation of \(a\). Outside, the squared factor is \(1-4(\Re a+B)(\Re\alpha+B)/|a+\bar\alpha+2B|^2\), so the negative logarithms cost \(O(B^2\sum_{|a-\alpha|>C_0B}|a-\alpha|^{-2})=O_a(B\log B)\). The derivative prefactor contributes just \(O_a(\log B)\). For the probe factors with \(x_j\ge4B\) and large \(B\), the same squared-modulus identity gives negative logarithm at least \(cB/x_j\), with universal \(c>0\). Hence the logarithm of the boxed upper bound is at most
\[
O_a(B\log(B+2))-cB\log(N/B)
\]
when \(N\gg B\). For \(B=N^\delta\) with a sufficiently small fixed \(\delta>0\), this is \(\le-c_a N^\delta\log N\) for large \(N\). The estimate holds simultaneously for any prescribed finite zero list by choosing \(\delta\) for the slowest listed coordinate.

## Consequence for the exact tournament matrix

A test for \(r\) distinct off-line pairs uses the same \(N\) for the \(2r\) marked coordinates. When the boxed bound is less than \(1/(8\sqrt r)\) on each of them, project each \((e_a-e_{a^*})/\sqrt2\) into \(\mathcal V_N\). The operator norm of the error in all \(r\) columns is \(<1/4\). The signed Gram form of the projected columns is therefore negative definite, since the perturbation from \(-I_r\) is \(<2(1/4)+(1/4)^2\). This is a finite prefix certificate at integers beyond the zero strip, not evaluations near any pole. It resolves the finite test scale given the marked zero data, but does not establish that those data contain no off-line zeros.

Archive transfers: [the marked integral lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keeps the coordinate and its cost rather than just recording that it survives; [shrinking dyadic GRH packets](https://github.com/eliottcassidy2000/math/commit/692c988b85f83794a41ffe346d7e78ef77e86175) pay extrapolation quantitatively and keep geometric spacing separate from analytic growth; [the log-frequency model defect](https://github.com/eliottcassidy2000/math/blob/a2222584a3eefb4bd8ff83abc88b73e75191ccc6/research/grh-tournament-prime-pair-mellin-symbol-and-sharp-defect.md) concerns a genuinely different infinite-rank surrogate. The Blaschke factors above quantify detection in the exact arithmetic form.
