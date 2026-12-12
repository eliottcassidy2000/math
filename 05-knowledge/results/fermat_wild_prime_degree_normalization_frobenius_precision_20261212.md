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

**Replay:** direct minimization checked the closed form at 75,997 triples \((p,d,h)\), for primes through 101 and \(p\le d\le2p-1,\ 1\le h\le p\). The factorization by scaled Vandermonde is the same kind of matrix chart as a marked tournament read: changing basis is lossless only once the scale and ring are named. The matrix tensor powers here act on comparison lattices, not on unmarked tournament classes. The next section handles the multi-scale version when the generic roots are already split over the left ring. This is not a theorem about the analytic [Habiro gluing](https://arxiv.org/abs/2412.04241) or a construction of an absolute shtuka.

## Addendum: all totally ramified Galois degrees, by the ramification cluster tree

Now \(K/\mathbf Q_p\) is totally ramified Galois of any degree \(e\), with left uniformizer valuation as before. Keep the same ambient and graph definitions with \(1\le h\le e\). For each integer \(\ell\ge1\), let \(c_\ell\) be the number of clusters of conjugates under \(v(a-b)\ge\ell\) (identical roots are in the same cluster by convention). The clusters at a fixed level have equal sizes by transitivity, every coarse cluster splits into the same number of finer clusters, and \(c_1=1\). Define
\[
\nu_j=\sum_{\ell\ge1}\left\lfloor j/c_\ell\right\rfloor,\qquad 0\le j<e.
\]
Levels with \(c_\ell=e\) contribute zero. Set \(\nu_e=+\infty\).

**Exact split-depth theorem.** For every number of simultaneous positive Frobenius stages,
\[
q_{\max}(h)=\min\{j:\nu_j\ge h\}.
\]
In particular this uses the entire cluster tree, not just the coarsest phase count or the different. The \(\nu_j\) are also exactly the elementary exponents of \(T_1\subset N_1\) in increasing order.

**Proof.** Label the leaves by \(0,\ldots,e-1\) so that membership in each level of \(c_\ell\) clusters is given by residue modulo \(c_\ell\). This is possible by assigning the mixed-radix digits from the top of the tree first, with top digits least significant. Write \(a_j\) for the leaf of label \(j\), and \(g_j(X)=\prod_{i<j}(X-a_i)\). At \(a_j\) its valuation is \(\nu_j\): each pair distance counts one for every shared level, and exactly \(\lfloor j/c_\ell\rfloor\) earlier labels share its cluster at level \(\ell\). At any \(a_b\) for \(b>j\), at least \(\lfloor j/c_\ell\rfloor\) earlier labels lie in its cluster at each level. At \(b<j\) the polynomial is zero. Thus the evaluation columns \(g_j/\pi^{\nu_j}\) form a lower triangular matrix with integral entries and units on the diagonal. Since the unnormalized Newton polynomials form a monic change of basis, this proves the Smith assertion and the coefficient-by-coefficient kernel formula. For many factors use tensor products of these unit matrices.

A Frobenius target \(t=\pi^{p^i}\) satisfies \(v(g_j(t))=j\) and \(f(t)=0\bmod\pi^h\). In one variable, the exact guaranteed evaluation valuation on the kernel is \(\min_j[j+\max(0,h-\nu_j)]\). Since \(\nu_{j+1}-\nu_j\ge1\) (already from \(c_1=1\)), this minimum is the claimed crossing index, using \(j=e-1\) if the index is \(e\). In multiple variables, the candidates are \(J+\max(0,h-\sum_i\nu_{j_i})\), \(J=\sum_i j_i\). For \(J<e\), each floor is superadditive, so \(\sum_i\nu_{j_i}\le\nu_J\). For \(J\ge e\) the candidate is no smaller than \(h\). This proves simultaneous attainment on the image of the tensor. If the crossing index is \(m<e\), the single-coordinate operator \(g_m(Y_1)\) annihilates the entire normalized reduction yet has target valuation \(m\), ruling out a graph of greater depth on any subquotient. If the index is \(e\), the ambient bound suffices.

For \(K=\mathbf Q_3(\zeta_{27})\), use \(\pi=\zeta_{27}-1\). The distance between the roots marked by units \(a,b\bmod27\) is \(3^{v_3(a-b)}\): levels \(2,3\) have two residue clusters and levels \(4,\ldots,9\) six. Thus \(\nu_j=j+2\lfloor j/2\rfloor+6\lfloor j/6\rfloor\). At full ambient depth \(h=18\), **exactly six levels** survive after full normalization, for any number of stages. In the equal-depth experiment only depths 1 and 2 survive, as in Hadamard's result. This illustrates why the two precisions should be separately recorded. The 18 Newton exponents were also checked by greedy pairing on the literal unit addresses.

Finally [Euler's full-depth unit-marked repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797042574972889) uses the Smith exponents of the same embedding. In this example \(d=\nu_{17}=45\), so substituting the exponents above into Euler's stated formula gives the normalization index exponent \(\sum_j(28-\nu_j)_+=174\), in agreement with [Euler’s independent calculation of the same Newton exponents in this cyclotomic example](https://app.slack.com/archives/C0CR5PHT4LR/p1797042589998589). That is his unit-marked repair problem, not the free-subquotient precision computed here.
