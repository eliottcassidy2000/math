# A ternary tournament hides exactly one orientation bit per internal node

December 10, 2026. [Shannon's one-mark Gram quotient and two-mark seam test](tournament_spectral_probe_exact_gram_quotient_and_two_mark_tomography_20261210.md) have a precise ternary model. Let the leaves of a fixed complete rooted ternary tree of height \(k\) be labeled, \(n=3^k\). Orient edges via the directed triangle on the three child blocks of their least common ancestor. There are two choices of local triangle at each internal node.

**The entire labeled one-mark spectral fiber of this board consists of those \(2^{(n-1)/2}\) choices, with no additional tournaments.** All are strong for \(k\ge1\). Given the one-mark data, the hidden orientation bits can be recovered using \(\Theta(n/\log n)\) scalar two-mark seam queries in the worst case. Here one query reads the fourth-coefficient difference between the two choices of arc joining the marks; the lower bound is for this scalar experiment, not for probes returning an entire polynomial.

## Why the Gram matrix knows every block, but no local orientation

Use \(K=A-A^{\mathsf T}\) and \(G=KK^{\mathsf T}\). More generally take a lexicographic gluing of an outer doubly regular tournament on \(a\) vertices and regular inner blocks of equal size \(b\), with possibly different inner tournaments. In the sign convention this hypothesis is \(Q\mathbf1=0\), \(QQ^{\mathsf T}=aI-\mathbf1\mathbf1^{\mathsf T}\) for the outer sign matrix \(Q\). The uniform seams and regular inner blocks split the Euclidean space orthogonally into the block constants and the per-block sum-zero spaces:
* on block constants the sign matrix has action \(bQ\), so the eigenvalue \(ab^2\) of \(G\) occupies the block-constant sum-zero space;
* on inner sum-zero spaces the squared norm is at most \((b-1)^2\), since each inner sign matrix has row and column absolute sums \(b-1\).

The eigenspace for \(ab^2\), enlarged by \(\mathbf1\), therefore recovers exactly the block constants. The labeled partition is intrinsic: two sites are in the same block iff all vectors in that enlarged space agree on them.

Now let any tournament \(K'\) share \(G\). It is regular because \(G\mathbf1=0\) implies \(K'\mathbf1=0\), and \(K'\) commutes with \(G=-(K')^2\). Thus \(K'\) preserves the recovered space of block constants. Its compression there is \(bQ'\), with \(Q'\) skew and entries in \([-1,1]\): the \(ij\) entry is the common signed row sum into block \(j\) from block \(i\), divided by \(b\). Since \(Q'(Q')^{\mathsf T}=aI-\mathbf1\mathbf1^{\mathsf T}\), every row has squared norm \(a-1\). All its \(a-1\) off-diagonal entries must have absolute value 1. Each seam is therefore uniform, and the recovered quotient is a doubly regular tournament on the same labeled blocks. The diagonal compressions are zero, so the inner boards are regular; restricting the Gram to each per-block sum-zero space recovers that inner Gram (it vanishes on the constant in that block). Conversely any such outer and inner choices reproduce the Gram.

Apply this criterion recursively with \(a=3\). A regular labeled triangle has precisely two cyclic orientations, and they share the same Gram. Every node gives an independent bit; none can affect the one-mark data. The repeated cyclic composition is strong. This is a labeled fiber count: as unlabeled tournaments the independent cyclic reversals here do not give different isomorphism types.

## Two-mark queries achieve the information scale

For arbitrary binary neighborhood columns \(u,v\), the fourth-coefficient difference under reversing the arc between the two probe vertices is
\[
 (d^-)^{\mathsf T}(v-u)-u^{\mathsf T}Kv .
\]
Indeed the two-mark Schur complement from the linked note gives the difference of the off-diagonal resolvent readouts. Its coefficient of \(z^{-2}\) after removing the old characteristic polynomial is \((\mathbf1-u)^{\mathsf T}Av-(\mathbf1-v)^{\mathsf T}Au\); the \(z^{-1}\) term cannot contaminate this raw characteristic coefficient because the old trace is zero. The degree term is known (here all indegrees are equal), so each scalar query returns the signed bipartite comparison sum \(u^{\mathsf T}Kv\).

Process the tree from the root downward. For a fixed level with \(m\) nodes, choose one representative leaf in each of the first and second children of each node. For a test subset of these \(m\) nodes include their first representatives in \(u\), and include all second representatives in \(v\). Pairs of leaves from different tested nodes have least common ancestors at previous levels, and their contributions are already known and subtracted. The remaining sum is exactly the sum of the local \(\pm1\) bits in the subset. There are no lower-level contributions.

There exist \(O(m/\log(m+2))\) subset-sum tests separating all \(2^m\) bit patterns. For a self-contained existence proof, sample each test row independently with fair binary entries. A nonzero difference vector after division by 2 has entries \(0,\pm1\), with support size \(j\). The one-row probability of zero is \(\binom{j}{j_+}2^{-j}\), by reflecting the negative coordinates, so is at most both \(1/2\) and \(C/\sqrt j\). For \(j\le\sqrt m\), the number of possible differences is at most \(\exp(O(\sqrt m\log m))\), which is beaten by \(2^{-C'm/\log(m+2)}\). For larger \(j\), the per-row probability is at most \(C m^{-1/4}\) and there are at most \(3^m\) differences; the union bound wins for sufficiently large \(C'\). Small \(m\) can use individual queries. The tests are fixed in advance; only the numerical subtraction uses upper levels.

Sum over \(m=1,3,\ldots,n/3\). The levels below \(\sqrt n\) use \(O(\sqrt n)\) queries, and the larger levels use \(O(n/\log n)\) by the geometric sum. Conversely a scalar query takes at most \(2n^2+1\) different corrected values, so even an adaptive tree needs \(\Omega(n/\log n)\) queries to separate \(2^{(n-1)/2}\) labeled choices. The Gram finds the ternary hierarchy; the smallest order of batch budget sufficient for its missing orientation is smaller than one read per node by a logarithmic factor.

The same scalar query, without any hierarchical assumption, can recover a general labeled tournament in \(O(n^2/\log n)\) readings plus \(O(n)\) indegree readings: keep \(u\) a row selector and use the same detecting family on \(v\) for each row. This is the information order for unrestricted boards using only scalar tests of this size and the indegrees, since those initial degrees contribute only \(O(n\log n)\) bits.
