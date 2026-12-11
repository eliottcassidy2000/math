# The random deletion threshold for the first Petersen repair

Let \(Q\) be an elliptic quadratic on \(V=\mathbb F_2^{2m}\), \(m\ge2\). Each \(Q=1\) mark is independently deleted with probability \(p_m\). The full mark set needs field-norm degree \(m+1\). We ask for the first *minimum-size repair* permitting degree \(m\): an entirely deleted affine patch \(a+R\), with \(R\) totally singular of dimension \(k=m-2\), and \(a+R\) a marked coset in \(R^\perp/R\). There are ten patches for each \(R\) by the [Petersen-quotient classification](https://github.com/eliottcassidy2000/math/commit/0f6f8edde0a996f0eaa6f11fdc0e476281dc6ad2). Set
\[
 b=2^k,\qquad N=10\prod_{i=0}^{k-1}\frac{(2^{m-i-1}-1)(2^{m-i}+1)}{2^{k-i}-1}.
\]
If \(Np_m^b\longrightarrow \lambda\in(0,\infty)\), then the number of entirely deleted minimum repairs converges in total variation to \(\mathrm{Poisson}(\lambda)\). In the parametrization \(p_m=\exp[-(\log N+x)/b]\) with fixed real \(x\), the probability of seeing one or more minimum repairs tends to \(1-\exp(-e^{-x})\).

The center, expressed as a count of retained marks, is \((\log 2)m^2\,2^m(1+o(1))\); changing \(x\) by one changes this expected count by approximately \(2^{m+1}\). This is a threshold for a *minimum* repair. A larger deletion pattern can allow a degree-\(m\) kernel even if no minimum repair is present.

## The overlap estimate that makes the threshold sharp

Write \(G_m(t)\) for the number of totally singular \(t\)-spaces. The same basis count used for the repair formula gives
\[
 G_m(t)=\prod_{i=0}^{t-1}\frac{(2^{m-i-1}-1)(2^{m-i}+1)}{2^{t-i}-1}
 \asymp 2^{\,2mt-\frac32t^2-\frac12t}\quad (0\le t\le k),
\]
with absolute multiplicative constants: the leftover factors are bounded convergent products of \(1\pm2^{-j}\). In particular \(\log_2 N=\frac12m^2+O(m)\).

Two independently and uniformly sampled patches have uniform singular directions \(R,R'\). The probability that a fixed totally singular \(t\)-space is contained in \(R'\) is \({k\brack t}_2/G_m(t)\): use the singular-subspace incidence count, or note that reduction by that fixed space gives the same elliptic quotient at each choice. Union-bounding the \({k\brack t}_2\) candidates in \(R\) therefore gives
\[
 \Pr(\dim(R\cap R')\ge t)
 \le { {k\brack t}_2^2\over G_m(t)}
 \ll 2^{-(t^2+7t)/2}.
\]
The square here is substantive: one factor chooses a direction inside the first patch, the other counts the required incidence inside the second.

For distinct affine patches \(A,B\), any overlap has size \(s=2^{\dim(R\cap R')}\) and \(s\le b/2\). Let \(L=\lceil 4\log_2 m\rceil\). If \(\dim(R\cap R')\le k-L\), then \(-s\log p_m=O(m^2\,2^{-L})\), so the covariance multiplier \(p_m^{-s}-1=o(1)\) uniformly. If their common direction has dimension greater than \(k-L\), that event has probability \(2^{-\frac12m^2+O(m\log m)}\); its multiplier is at most \(p_m^{-b/2}=2^{\frac14m^2+O(m)}\). Hence, on averaging over pairs of distinct patches,
\[
 \mathbb E[\mathbf 1_{A\ne B}(p_m^{-|A\cap B|}-1)]=o(1).
\]
In particular the sum of all off-diagonal covariances is \(N^2p_m^{2b}o(1)=o(1)\). Conditioning on the full deletion of a patch is realized simply by forcing its marks to be deleted, leaving every other deletion bit intact. This is a positive-relation coupling; the [Stein–Chen positive-relation bound](https://www2.math.uu.se/~svantejs/papers/sj115.pdf#page=7) bounds total variation from the Poisson law with the same mean by a bounded factor times the sum of these covariances and \(Np_m^{2b}\), both tending to zero.

Finally \(|Q^{-1}(1)|=2^{2m-1}+2^{m-1}\), while \(1-p_m\sim(\log N)/b\) and \(\log N=\frac12(\log2)m^2+O(m)\). Multiplying gives the retained count at the center and the window width above.

### Distinction to keep

The rank-four geometric obstruction persists in all ranks, but its minimally sufficient deletions are exponentially large affine patches. The probabilistic threshold is governed by competition between their count and their overlap, not by independent deletion of a single representative per quotient. This statement does not assert a transfer to Frobenius or a distribution for actual arithmetic marks.
