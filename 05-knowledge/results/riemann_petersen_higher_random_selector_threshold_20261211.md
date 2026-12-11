# A switch of mechanism beyond the first random Petersen saving

Let \(Q\) be nondegenerate elliptic on \(\mathbb F_2^{2m}\), and independently delete each \(Q=1\) mark with probability \(p\). A norm of degree at most \(2m-d\) exists iff some \(d\)-space intersects no retained marks. The [first saving](https://github.com/eliottcassidy2000/math/commit/c103d81677ab85a5682856a37c3c05375c5652e8), \(d=m\), is governed by the minimum patches lifted from Petersen. For every **fixed** \(j\ge1\), the higher threshold \(d=m+j\) instead comes from the abundant near-balanced kernels, not the deterministic optima.

Put \(G={2m\brack d}_2\), \(H=2^{d-1}\), and
\[
 p=\exp[-(\log G+x)/H].
\]
For fixed real \(x\), the number of admissible \(d\)-spaces converges in total variation to \(\mathrm{Poisson}(e^{-x})\). With probability \(1-o(1)\), none have small polar rank (in particular, none are minimum patches). The shift in critical scale has a concrete explanation: the ambient Grassmannian has \(2^{m^2+O_j(1)}\) candidates, while minimum deletions vary on a singular family of log-size \(\frac12 m^2+O_j(m)\). The saving in patch size wins this comparison only at the first rung.

## Proof

Write \(2s\) for the polar rank of \(W\). A small-rank space (\(s\le m/16\)) is determined by its polar radical \(R\), of dimension \(r=d-2s\), and a \(2s\)-space in \(R^\perp/R\). Counting isotropic ordered bases as in the first-saving proof gives at most \(C2^{2mr-\frac32r^2+\frac12r}\) choices for \(R\), and at most \(C2^{2s(2m-2r-2s)}\) inside the quotient. Thus the number of small-rank spaces is \(2^{(5/8)m^2+O_j(m+\log m)}\) or less. By the quadratic deletion ladder, each has at least \(H(1-2^{-(j+1)})\ge 3H/4\) marks. Since \(\log_2 G=m^2-j^2+O(1)\), the expected number of successful small-rank spaces tends to zero.

For all other spaces, the number of marks is \(H(1+O(2^{-m/16}))\) uniformly. Their individual probabilities of success are \(p^H(1+o(1))=e^{-x}(1+o(1))/G\), again uniformly. The high-rank spaces comprise \(1-o(1)\) of the Grassmannian, so their total mean tends to \(e^{-x}\).

For two distinct high-rank spaces with intersection of codimension \(q\) within each, let \(s_{12}\) be the number of marks in that intersection. With \(L=\lceil4\log_2 m\rceil\), if \(q\ge L\) then \(s_{12}\le 2^{d-L}\) and \(p^{-s_{12}}=1+o(1)\). For \(1\le q<L\), restriction to a codimension-\(q\) subspace loses at most \(2q\) polar rank (remove \(q\) rows and columns of the polar matrix). Thus
\[
 s_{12}\le 2^{d-q-1}(1+2^{-m/16+L})
 \le (H/2)(1+o(1)).
\]
The relative number of exceptional close pairs is very small. Indeed for two independent uniform \(d\)-spaces the probability that the intersection contains a \(t\)-space is at most \({d\brack t}_2^2/{2m\brack t}_2\), by the incidence argument in the first Poisson proof; at \(t=d-L\) this is \(2^{-m^2+O_j(m\log m)}\). The worst covariance multiplier there is at most \(2^{m^2/2+o(m^2)}\). Hence the sum of off-diagonal covariances tends to zero, as does the sum of squared individual probabilities. Forcing deletion of the marks of one space gives the positive coupling for the [Stein–Chen bound](https://www2.math.uu.se/~svantejs/papers/sj115.pdf#page=7) exactly as before. The rare small-rank class can be added without changing the limit.

For the first saving the retained-mark budget at its center is asymptotic to \((\log 2)m^2\,2^m\). For fixed \(j\ge1\) it is asymptotic to \((\log 2)m^2\,2^{m-j}\). The ratio is \(2^{-j}\), but it hides a change from a single-mark repair in a Petersen quotient to an essentially full-Grassmannian search. This concerns the random binary deletion model only.
