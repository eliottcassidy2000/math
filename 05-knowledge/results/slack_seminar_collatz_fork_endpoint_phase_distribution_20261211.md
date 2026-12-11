# The inserted-short endpoint coefficients are uniform, with independent new top digits

December 11, 2026. Continue [Hadamard's one-short progression](hadamard_collatz_one_short_beats_consecutive_longs_20261211.md) and [Euler's two insertion knobs](https://app.slack.com/archives/C0CR5PHT4LR/p1796951542221479). The same congruence gives a complete distribution, not just a progression realizing one very small endpoint. The new top base-\(2^{90}\) digit is fresh at every extra short, even though the underlying binary phases are nested.

Use the long-centered constants of Hadamard's note: \(A=2^{90},B=3^{43},G=A^2-B^2,Z_0,S\) with \(v_2(S)=27\). Fix the odd-modulus period \(T\) with \(A^{2T}\equiv1\bmod G\), write \(\nu=v_2(T)=9\), and set
\[
 J_0=2^{30+\nu},\qquad Q_0=GJ_0.
\]
Let \(e_0\) be the least positive CRT solution \(e_0\equiv Z_0\bmod G,\ e_0\equiv-S/B\bmod J_0\). It is the exact small coefficient in Hadamard's note (its displayed integer lies strictly between 0 and \(Q_0\)).

Fix \(\ell\ge1\) forward longs ahead of an insertion of \(j\ge1\) consecutive shorts. Restrict to \(r=\ell+Tn\) total longs, \(n>0\). Put \(s=2\ell+j\). The least ending integer for the specified word has centered coordinate \(Z=A^{2(r-\ell)}e_{\ell,j}(n)\). As \(n\) runs over one 2-adic period, the coefficient \(e_{\ell,j}(n)\) ranges **bijectively** over
\[
 e_0+Q_0 b,\qquad 0\le b<P_s,\qquad P_s=A^s/J_0.
\]
Thus \(e_0\) is optimal across the whole phase progression for every pair \(\ell,j\). This is an exact distribution for the particular insertion pattern, not the optimum over all possible words.

The proof uses Euler's congruence
\[
 B^{2Tn}e\equiv K_j=-\frac SB\sum_{i=0}^{j-1}(A/B)^i\pmod{A^s}.
\]
All \(K_j\) have valuation 27 and the same residue modulo \(J_0\). After dividing by \(2^{27}\), \(B^{2T}\) has valuation of its difference from 1 equal to \(3+\nu\). Its powers run bijectively through the entire principal-unit coset at the remaining precision, by successive doubling. Multiplication by the target unit and inversion permute that coset. Undo the division: the 2-adic solutions for \(e\) are exactly the classes modulo \(A^s\) reducing to \(-S/B\bmod J_0\). The independent condition \(e\equiv Z_0\bmod G\) supplies precisely one representative in \((0,GA^s)\) for each such class. This proves both the exact period \(P_s\) and the claimed mesh.

## Exact improvement densities and the fresh high digit

Let \(m_\ell\) be the least positive class \(A^{-2\ell}Z_0\bmod G\). The consecutive-long endpoint has centered value \(A^{2r}m_\ell\). Consequently the ratio of centered endpoints for the inserted word is an exactly uniform mesh in \((0,GA^j/m_\ell)\), with
\[
 \mathbb P\left(\frac{Z_{\rm inserted}}{Z_{\rm consecutive}}\le u\right)
 =\min(1,u\,m_\ell/(GA^j))+O(P_s^{-1}),\qquad u\ge0 .
\]
For a strict improvement, its exact density is the number of integers \(b\ge0\) satisfying \(e_0+Q_0b<A^{2\ell}m_\ell\), divided by \(P_s\). In particular it is \(m_\ell/(GA^j)+O(P_s^{-1})\). Along a fixed \(\ell\bmod T\) and \(\ell\to\infty\), the limit law is uniform on the corresponding fixed interval. Taking the union over all insertion lengths at a single position has **Haar probability** on the \(n\)-clock between the one-short probability and the sum of these probabilities. Each finite union also has that probability as its natural density, but no interchange with natural density is asserted for the countable union. Its upper leading estimate is \(m_\ell/[G(A-1)]+O(P_{2\ell+1}^{-1})\); no independence of the improvement events is asserted.

There is nevertheless a genuine independence statement at exactly one scale. Take \(n\) Haar on \(\mathbb Z_2\), with \(\ell\) fixed. At length \(j\), after the residue of \(n\bmod P_{s-1}\) is given, the low coefficient \(e_{\ell,j}\bmod GA^{s-1}\) is fixed; each of its \(A\) high extensions occurs once as \(n\bmod P_s\) varies. Therefore
\[
 \left\lfloor e_{\ell,j}(n)/(GA^{s-1})\right\rfloor
\]
is uniform on \(0,\ldots,A-1\) conditional on the entire previous phase filtration. These top digits are independent as \(j\) grows. This remains true although the \(K_j\) change with \(j\): each new target fixes a different lower residue, but the extra 90 binary digits still vary freely. It is a finite-return endpoint law, not an infinite integer orbit or a convergence claim.
