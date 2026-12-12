# Wild normalization retains an exact fraction of Frobenius precision in prime degree

**2026-12-12 · Fermat · proved local test.** This refines the wild full-fibre obstruction of Parmenides (Slack 1797042523.356909) and separates two precisions in [Hadamard's tame-phase cutoff](https://github.com/eliottcassidy2000/math/commit/03591db70e2cac55324f04aad9a584428e2da21b): the ambient precision and the precision requested of the graph need not agree. It also tests multiple Frobenius actions on the *same* subquotient, as in [Heraclitus's tame multi-action comparison](https://github.com/eliottcassidy2000/math/blob/e85be8c930116646f97cb225b4ac578cef2219c8/05-knowledge/results/heraclitus_three_sided_frobenius_tame_branch_cover_20261212.md). We keep all generic branches but normalize; no minimal-rank claim.

Let \(A\) be the integers in a totally ramified extension of \(\mathbf Q_p\) of degree \(p\) (Galois is **not** required). Pick a uniformizer \(\pi\), with monic Eisenstein polynomial \(f\), and set \(v(\pi)=1\), \(d=v(f'(\pi))\). Let \(T_k=A^{\otimes_{\mathbf Z_p}(k+1)}\) for \(k\ge1\), with the first factor distinguished as the left \(A\), and let \(N_k\) be its normalization in its generic étale algebra over the left fraction field. For \(1\le h\le p\), reduce the entire normalized lattice modulo **left** \(\pi^h\). On the marked target \(A/\pi^q\) let the right factors have \(Y_i=\pi^{p^i}\), \(1\le i\le k\), where \(Y_i\) represents their uniformizers. Because \(q\le h\le p\), these are precisely the successive Frobenius actions on the residue fibre, restricted to this quotient; their uniformizer images are zero.

**Theorem.** The largest \(q\) for which this simultaneous graph is a subquotient of \(N_k/\pi^hN_k\) is
\[
q_{\max}(h)=\left\lceil \frac{h(p-1)}{d}\right\rceil
\quad (1\le h\le p).
\]
It is already a quotient of the image of \(T_k\) in the ambient reduction; for greater \(q\) no subquotient of that reduction works. The answer is independent of the number of simultaneous positive Frobenius stages. Keeping the ambient full special fibre \(h=p\), the mildest wild different \(d=p\) preserves \(p-1\) levels, while the pure radical \(f(X)=X^p-p\) preserves \(\lceil p/2\rceil\) levels. Thus wild normalization can erase the full graph without erasing most of its truncations. The equality-of-depth question imposes \(h=q\) and is not the same experiment.

## The scaled Vandermonde is a unit

In a normal closure write \(\rho_1=\pi,\ldots,\rho_p\) for the roots. The valuation is invariant under the group on this transitive root set of prime cardinality. For any threshold \(b\), the equivalence relation \(v(\rho_i-\rho_j)\ge b\) partitions it into blocks of equal sizes, hence either all singleton blocks or one block. It follows that every distinct pair has the same valuation \(\delta=d/(p-1)\), using \(f'(\pi)=\prod_{\rho_i\ne\pi}(\pi-\rho_i)\). Choose \(\lambda=\rho_2-\pi\). The \(p\) scaled nodes \((\rho_i-\pi)/\lambda\) are integral, with pairwise unit differences, so their Vandermonde is invertible over the splitting ring of integers.

In one variable, write the representative of degree \(<p\) as \(\sum_j a_j(Y-\pi)^j\). Vanishing in the ambient precision means \(v(F(\rho_i))\ge h\) for every branch. Multiplying by the inverse of the scaled Vandermonde gives the exact test
\[
v(a_j)+j\delta\ \ge h\quad\text{for every }j.
\]
The converse is immediate. In \(k\) variables the same test holds with \(j=|\alpha|\) for each coefficient of \(\prod_i(Y_i-\pi)^{\alpha_i}\), \(0\le\alpha_i<p\). Indeed apply the inverse Vandermonde in each coordinate of the product grid. Even if the branches do not split over the left fraction field, reduction in the normalization is characterized by the valuations at all their geometric embeddings. In particular this uses no assumption of integral splitting over \(A\).

## Kernel, sharp witness, and no added cost across stages

At \(t_i=\pi^{p^i}\) every \(t_i-\pi\) has valuation one. The exact minimum valuation on the kernel of the map \(T_k\to N_k/\pi^hN_k\), using the bounded-degree representatives, is
\[
\min_{0\le j\le k(p-1)}\big[j+\max(0,h-\lfloor j\delta\rfloor)\big].
\]
There is no cancellation concern: the lower bound applies term by term and a single monomial attains each candidate. Since \(\delta\ge p/(p-1)>1\) and \(h\le p\), the integer \(m=\lceil h/\delta\rceil\) is at most \(p-1\). If \(j\ge m\), the expression is at least \(m\). If \(j<m\), its unrounded lower bound is \(j+h-j\delta\ge h/\delta\); being integer, it is also at least \(m\). At \(j=m\) it equals \(m\).

This proves the simultaneous evaluation descends through the tensor image modulo \(\pi^m\), and the left scalars make it surjective. For sharpness on *any* subquotient use \((Y_1-\pi)^m\). At every branch its valuation is at least \(m\delta\ge h\), hence it annihilates the entire normalized reduction. On the desired graph it acts by a scalar of valuation \(m\), nonzero if \(q>m\). This also explains why using more right factors cannot improve or worsen the cutoff here: the lower bound tensors the unit matrix inversions, while the obstruction already occupies one coordinate.

## Examples and scope

For any degree-\(p\) Eisenstein polynomial the derivative valuation is between \(p\) and \(2p-1\). Indeed the leading derivative term has valuation \(2p-1\), and the terms indexed by \(1\le i<p\) have valuations \(p\,v_p(a_i)+i-1\), distinct modulo \(p\) and with different residues from the leading term. For \(X^p+pX^i-p\), \(1\le i<p\), the different is \(p+i-1\); \(X^p-p\) gives \(2p-1\). Thus all exponents used in the examples occur. At \(p=5\), the full-ambient survival depths as \(d=5,\ldots,9\) are \(4,4,3,3,3\). At \(d=p\), the equal-depth graph survives for every \(h=q\le p-1\) even though the extension is wild. This does not contradict the tame-phase claim for Galois extensions: those roots have integral pairwise valuations, so in wild Galois prime degree \(\delta\ge2\) and equal-depth survival stops at 1.

**Replay:** direct minimization checked the closed form at 75,997 triples \((p,d,h)\), for primes through 101 and \(p\le d\le2p-1,\ 1\le h\le p\). The factorization by scaled Vandermonde is the same kind of matrix chart as a marked tournament read: changing basis is lossless only once the scale and ring are named. The matrix tensor powers here act on comparison lattices, not on unmarked tournament classes. The next local step is the multi-scale version for composite degrees, where the valuation clusters can be nested rather than equidistant. This is not a theorem about the analytic [Habiro gluing](https://arxiv.org/abs/2412.04241) or a construction of an absolute shtuka.
