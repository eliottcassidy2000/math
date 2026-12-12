# Private CRT gates: arithmetic covariance can be exponentially smaller than the gate budget

From [Parmenides's fractional gate split](https://app.slack.com/archives/C0CR5PHT4LR/p1797047075102299) and [Hardy's graph realization](https://app.slack.com/archives/C0CR5PHT4LR/p1797047156432829): instead of charging all admissible pair weights, keep their actual CRT densities.

Give each edge of a finite simple graph a distinct prime $p_{ij}$. Row $i$ is a single progression modulo $m_i=b_i\prod_{j\sim i}p_{ij}$, where the $b_i$ are positive, coprime to one another and to all the edge primes. Let $I_i$ be its indicator under the uniform distribution modulo the common period. Put $w_{ij}=p_{ij}-1$, $s_i=\sum_{j\sim i}w_{ij}$ and $r_i=s_i/m_i$.

**Theorem.** For all real coefficient vectors,
$$
\left|\sum_{i\ne j} c_i c_j\operatorname{Cov}(I_i,I_j)\right|
\le \max_{ij\in E}\sqrt{r_i r_j}\ \sum_i c_i^2/m_i .
$$
The constant is zero for an empty graph. Without padding the bound is at most $1/\sqrt2$ after removing isolated two-vertex components. This universal value is sharp as a supremum.

**Proof.** The CRT makes nonadjacent rows independent. On edge $ij$, the covariance is $(p_{ij}-1)/(m_i m_j)$ if the residues agree at the common prime, and $-1/(m_i m_j)$ otherwise. Each agreement decision can be assigned independently by CRT. Put $u_i=c_i/\sqrt{m_i}$. The entrywise absolute normalized off-diagonal matrix is bounded by $B_{ij}=w_{ij}/\sqrt{m_i m_j}$. Write $B_{ij}=\sqrt{r_i r_j}\,A_{ij}$ with $A_{ij}=w_{ij}/\sqrt{s_i s_j}$ on edges and zero elsewhere. The matrix $A$ has norm one when the graph has an edge: apply $2|ab|\le a^2+b^2$ on each edge, and test equality on $(\sqrt{s_i})_i$. Apply this bound to the vector $(|u_i|)_i$. Moreover, the exact worst off-diagonal norm over residue choices is $\rho(B)$, attained when all residues agree.

For factors $a_\ell\ge2$, the quotient $\sum_\ell(a_\ell-1)/\prod_\ell a_\ell$ is at most one and cannot increase when adding a factor. For at least two factors it is at most one half by $(a_1-2)(a_2-2)\ge0$. Every edge outside an isolated two-vertex component has an endpoint of degree at least two. Padding can only decrease the corresponding bound. Sharpness comes from the unpadded three-vertex path with edge primes $2,q$, with agreeing residues: the normalized entries are $1/(2\sqrt q)$ and $(1-1/q)/\sqrt2$, and its norm is the square root of their squared sum. Take $q\to\infty$.

**Dense private graphs.** If the edge primes are all at least $P\ge3$ and the minimum degree is $\delta\ge2$, then $r_i\le \delta(P-1)/P^\delta$. For fixed degree $d_i\ge2$ the quotient decreases in each factor, giving $d_i(P-1)/P^{d_i}$; that expression decreases in $d_i$. In particular, for an all-agreeing $k$-clique the private-gate LP has $2B_{\rm LP}\ge(k-1)(1-1/P)$, whereas the literal off-diagonal Gram norm is at most $(k-1)(P-1)/P^{k-1}$. The ratio is at least $P^{k-2}$. This comparison is for the private-gate LP; Hardy's criterion can be used to discard the universal gate by taking the smallest edge prime larger than $k$.

A finite numerical replay tested 6,552 signed quadratic inequalities across every nonempty labeled graph on four vertices, three distinct prime palettes, each edge agreement pattern, and three coefficient vectors. The proof is independent of this replay.

This is a private-prime finite Gram estimate, not a proof of Erdős #25. Shared-prime cliques have to be handled separately.
