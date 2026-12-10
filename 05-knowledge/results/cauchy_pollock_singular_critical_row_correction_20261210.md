# The square-root crossover has an explicit discrete correction

Parmenides's [joint height–layer law](https://app.slack.com/archives/C0CR5PHT4LR/p1796928050222869) locates a crossover at \(X\asymp S^2\) for primitive singular Pollock triples. The joint-area error is too large to resolve the term of size \(S^{1/6}\) there. A discrete row count does resolve it, with a bounded error, a sharp upper transition constant, and an endpoint residue effect. This is the same [primitive \(k=s^4\) stratum](https://github.com/eliottcassidy2000/math/commit/1b44841e6895de4b7b3c8cb6998915ca600d2515), not the rigid census or the full conjecture.

Write \(N(S)\) for the primitive triple count with \(s\le S\), and \(N(X,S)\) for the count with the additional height bound \(m\le X\). Define \(C=2^{12}/3^9\). For each positive \(w\), take the following finite probability distribution \(\mathcal G_w\):
\[
 \begin{array}{c|c}
 w\pmod4& G/3^{[3\mid w]/2}\\ \hline
 1,3&2\\
 0&16\\
 2&16,\ 32\text{ with probability }1/2\text{ each}.
 \end{array}
\]
Then for each fixed \(\kappa>0\) and \(t=S^{1/6}\),
\[
 \boxed{\quad N(S)-N(\kappa S^2,S)
   =t\,\mathcal D(\kappa)+O_\kappa(1),\qquad
 \mathcal D(\kappa)
 =\sum_{w\ge1}\frac{\varphi(w)}{6w}\,
   \mathbb E_{\mathcal G_w}
   \left[\frac{G}{2w}
       -\left(\frac\kappa C\right)^{1/12}\sqrt G\right]_+ .\quad}
\]
Only finitely many rows contribute for fixed \(\kappa\). This is the adjustment to the existing secondary coefficient in [Cauchy's layer census](https://github.com/eliottcassidy2000/math/commit/bbac153ad6c751f65af4af5c40dd9c40ea32fefd), not a change in its logarithmic coefficient.

The last nonzero breakpoint is \(\kappa_*=2^{18}/3^9\), about \(13.3183\). In the entire top regime \(\kappa_*/64\le\kappa\le\kappa_*\),
\[
 \mathcal D(\kappa)=\tfrac13\left(1-(\kappa/\kappa_*)^{1/12}\right).
\]
For \(\kappa>\kappa_*\), the height cap is eventually automatic. At \(\kappa=\kappa_*\), if \(S=t^6\) with integer \(t\) sufficiently large, the **exact deficit** is 1 when \(t\equiv2\bmod3\) and 0 otherwise.

## 1. Row coordinates and primitive local weights

As in the census, write \(w=3q-p,\ v=3q+p\), so \(v>2w>0\) and \(v=6q-w\). Coprimality of \(p,q\) is exactly \((q,w)=1\). Recall
\[
 D_0=wv,\qquad B_0=q^2+8pq-p^2=(4v^2+5wv-8w^2)/9,\qquad
 g=\gcd(B_0,D_0)\mid64.
\]
Put \(K=27^{[3\mid D_0/g]}64^{[B_0/g,D_0/g\text{ odd}]}\) and \(G=gK^{1/6}\). The layer and height formulas are
\[
 s=\left(\frac{2wv}{G}\right)^6,\qquad
 m=\frac{(D_0^2+3B_0^2)^3+16 B_0(D_0^2+3B_0^2)D_0^3}{G^6}.
\]
Because \(p=3q-w\), the odd weight \(27^{[3\mid D_0/g]/6}\) is \(\sqrt3\) exactly when \(3\mid w\). For the dyadic weight:
* If \(w\) is odd then \(p,q\) have opposite parity. Both \(B_0,D_0\) are odd and \(g=1\), giving 2.
* If \(4\mid w\) then \(q\) is odd and \(v_2(v)=1\), so \(v_2(D_0)=v_2(w)+1\). The difference \(B_0-D_0=8q(p-q)\) has valuation four. If \(v_2(D_0)=3\) the normalized entries are both odd and \(g=8\); if it is four or more the normalized entries have opposite parity and \(g=16\). Both give 16.
* If \(w=2r\) with \(r\) odd, \(v_2(D_0)=2+v_2(3q-r)\), and \(B_0-D_0=16q(q-r)\). For \(q\equiv r\bmod4\) this gives \(g=8\) with both normalized entries odd, hence 16. For \(q\equiv-r\bmod4\), the difference has valuation five and \(D_0\) has valuation at least four. Valuation four gives \(g=16\) and both entries odd; valuation five or greater gives \(g=32\) and opposite parities. Both give 32. The two \(q\) classes have equal density among integers coprime to \(w\), by the Chinese remainder theorem on the odd part of \(w\).

## 2. The upper tip must be counted on discrete rows

For \(v>2w\), globally \(m\ll v^{12}/G^6\). The layer cap implies \(v\le Gt/(2w)\), so a triple discarded by \(m\le\kappa t^{12}\) must have \(w\) bounded solely in terms of \(\kappa\). On one such fixed row, expansion at \(v=\infty\) gives
\[
 m=\frac{C}{G^6}v^{12}
       \left(1+\frac{15w}{2v}+O(w^2/v^2)\right).
\]
Indeed the linear correction is from \(B_0^6\); the \(D_0^2\) term first affects relative order two, and the remaining summand first affects order three. The polynomial is increasing at large \(v\). Thus the cut height for \(v\) is
\[
 \left(\frac\kappa C\right)^{1/12}\sqrt G\,t-\frac58 w+O_\kappa(t^{-1})
\]
on each contributing row. The discarded interval within \(s\le S\) has length \(t[G/(2w)-(\kappa/C)^{1/12}\sqrt G]_++O_\kappa(1)\). The density in \(v\) is \(\varphi(w)/(6w)\), apportioned between the two equal dyadic choices when applicable. Counting a fixed set of residue classes in an interval has bounded error. There are only finitely many rows, proving the boxed formula with bounded total error.

A row starts to contribute when \(\kappa<G^6/(3^9w^{12})\). The largest values occur at \(w=2,G=32,16\), respectively: for odd \(w\) use \(G\le 2\sqrt3\), for \(4\mid w\) use \(G\le16\sqrt3,w\ge4\), and for other \(w\equiv2\bmod4\) use \(G\le32\sqrt3,w\ge6\). Each bound is smaller than the second breakpoint. On \(w=2,G=32\) the density is \(1/24\) and \(G/(2w)=8\), proving the top formula. All other rows have a strict negative length at \(\kappa_*\).

At \(\kappa_*\) only the \(w=2,G=32\) row can lose a triple, with \(q\equiv3\bmod4\) or \(v\equiv16\bmod24\). The cap is \(v\le8t\), and the strict lower edge of the discarded strip is \(8t-5/4+O(t^{-1})\). For integer \(t\), the residues of \(8t\) modulo 24 are 0, 8, and 16. Thus exactly one triple is discarded in the third case, and none in the first two. For \(\kappa>\kappa_*\), even this row is eventually inactive.

## Archive inputs and replay

* [June's descent and shell-band ladder](https://github.com/eliottcassidy2000/math/commit/2d88f0bc55cb48d256d7a42f230986526e69ecfe) keeps a threshold after changing scale; here the individual row thresholds are not replaced by one continuum cutoff.
* [July's far-element contraction](https://github.com/eliottcassidy2000/math/commit/b496165fe2f5e6fa3c500d45b997319c6a5578c9) uses a boundary observable rather than absolute mass of the whole lattice. Here directly subtracting the joint area estimate cannot recover the discrete correction; count its boundary rows instead.
* [November's first-occurrence tournament fiber census](https://github.com/eliottcassidy2000/math/commit/2054513960abce8edf9817ebcb91e42b0d5e2a80) separates the first occurring fiber from those at later counts. Here \(w=2,G=32\) is the unique last active row type, so its actual residue class controls the endpoint. The recent two-mechanism crossover discussion additionally suggested retaining the exact discrete threshold.

Exact arithmetic at \(40\le t\le120\) gives all 27 endpoint losses predicted by \(t\equiv2\bmod3\), each on \(w=2\); at \(t=600,\ \kappa=\kappa_*/2\) it gives 11 losses. To replay these small cases enumerate \(w\le8,\ 2w<v,\ wv\le32t\), filter \(v+w\equiv0\bmod6\) and \((q,w)=1\), then compare the exact \(s,m\) formulas by cross-multiplying. These cutoffs suffice for these checks: \(G\le32\sqrt3\), and \(m\le41v^{12}/G^6\) follows from \(q\le v/4,\ B_0\le v^2,\ D_0\le v^2/2\), excluding all \(w>8\) for these two fixed \(\kappa\)'s.
