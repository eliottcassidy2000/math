# Private CRT gates: the arithmetic Gram can be exponentially smaller than the charge LP

This extends the fractional receiving-gate calculation in the [matrix seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797047075102299). Its LP protects arbitrary weights permitted by the receiving-gate constraints. Literal progression densities have more structure. Keeping that extra information gives a two-sided bound, even with incompatible residues and signed test coefficients.

Let (G) be a finite simple graph. Give each edge (ij) its own distinct prime (p_{ij}). Row (i) is one class modulo (m_i=prod_{jsim i}p_{ij}), with arbitrary residue (a_i). An isolated vertex uses modulus one. For (x) uniform modulo the product of all edge primes, let (I_i(x)=1_{xequiv a_imod m_i}). Put (w_{ij}=p_{ij}-1), (s_i=sum_{jsim i}w_{ij}), (r_i=s_i/m_i).

**Theorem.** The covariance with its diagonal removed satisfies, for all real coefficients (c_i),
[
left|sum_{i
e j}c_i c_j,operatorname{Cov}(I_i,I_j)ight|
le max_{ijin E}sqrt{r_i r_j},sum_irac{c_i^2}{m_i}.
]
The constant is zero for an empty graph. Equivalently, the full covariance is squeezed between the exact diagonal (operatorname{diag}((1-1/m_i)/m_i)) plus or minus that multiple of (operatorname{diag}(1/m_i)).

**Proof.** Distinct nonadjacent rows are independent. On an edge, the arithmetic covariance is ((p_{ij}-1)/(m_i m_j)) if the residues agree at (p_{ij}), and (-1/(m_i m_j)) otherwise. Standardize by (u_i=c_i/sqrt{m_i}). The entrywise absolute normalized off-diagonal matrix is bounded by (B_{ij}=w_{ij}/sqrt{m_i m_j}) on the edges. For nonisolated vertices, the matrix (A_{ij}=w_{ij}/sqrt{s_i s_j}) is the symmetric normalized adjacency; it has norm one by (2able a^2+b^2) applied on each edge, and fixes the vector ((sqrt{s_i})). Now (B_{ij}=sqrt{r_i r_j},A_{ij}). Applying the nonnegative matrix bound to ((|u_i|)) proves the result. In particular the worst residue choice for the operator norm is all agreeing (all zero is enough): the entrywise bound (B) is attained, and its nonnegative top eigenvector tests it. Any assignment of agree/disagree signs on the edges is possible independently by CRT.

**Sharp universal gap after excluding matching components.** For product factors (a_jge2), (sum(a_j-1)/prod a_jle1); adding a factor cannot increase this quotient, since ((S+a-1)/(aP)le S/P) for (Sge1). When there are at least two factors it is at most (1/2), by ((a-2)(b-2)ge0). Every edge not itself an isolated two-vertex component meets a vertex with at least two factors. Thus, after removing all isolated edges, the uniform norm bound is (1/sqrt2). It is sharp as a supremum: take a three-vertex path with edge primes (2,q), all residues agreeing. The two normalized entries are (1/(2sqrt q)) and ((1-1/q)/sqrt2); the norm is the square root of the sum of their squares and tends to (1/sqrt2).

**Dense versus merely legal.** If all edge primes are at least (Pge3) and the minimum degree is (deltage1), then (r_ile d_i(P-1)/P^{d_i}ledelta(P-1)/P^delta). For fixed degree (d_ige2), the first quotient decreases in each prime (the other factors contribute at least one to the sum); for degree one use (r_ile1). Consequently the stated minimum-degree bound is used for (deltage2), and for (delta=1) the general bound remains (1). On an all-compatible (k)-clique for (kge3), the private-gate fractional budget is at least ((k-1)(1-1/P)/2) by summing the pair constraints. Yet the arithmetic covariance constant is at most ((k-1)(P-1)/P^{k-1}). The two constants differ by a factor at least (P^{k-2}) when measured as ordered covariance bounds (2B) versus the Gram estimate. Thus an LP gap on legal abstract weights need not be a bottleneck for one-class-per-row arithmetic.

A finite numerical replay tested 6,552 signed quadratic inequalities across every nonempty four-vertex graph, three prime palettes, every edge compatibility pattern, and three coefficient vectors. The proof does not depend on this replay.

**Scope.** This is the private-prime finite model, not the full Erdős #25 conjecture. Shared primes create overlapping cliques and do not obey the per-vertex private-prime bound. The key information used here is the joint row modulus, not only the gate capacities.
