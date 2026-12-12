# Two staircases, one boundary path, different integral attachments

**Exact local dictionary.** Growing the marked staircase by two can expose the same reflection-symmetric boundary path in two ways. The attachment to the old staircase distinguishes them. One attachment has the reduced critical lattice of a cycle, and its determinant labels the consecutive-leg branch of the Pythagorean tree.

## 1. The literal staircase comparison

Let $S_t=\{(i,j)\in\mathbf Z_{\ge0}^2:i+j\le t-1\}$ have the four-neighbor cell graph. Here $t=N-2$ for an order-$N$ tournament with a marked Hamilton spine, following the [two staircases archive](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/07-reflections/the-two-staircases.md). There are two natural inclusions into $S_{t+2}$:

- Put $S_t$ at its old coordinates. The complement is two diagonal bands $i+j=t,t+1$.
- Translate $S_t$ by $(1,1)$. The complement is the two legs $i=0$ or $j=0$, with one common corner.

In both cases the new induced graph is a path on $2t+3$ cells. The coordinate swap reverses that path. For the diagonal bands the path alternates between the two layers; for the legs it runs down one axis and out the other. Both have $2t$ old–new adjacency edges, but they attach differently. On the leg boundary exactly $2t$ new cells have one old neighbor. In the band case the two ends of the inner band have one old neighbor each, and its other $t-1$ cells have two. Thus the boundary-path isomorphism is **not** an isomorphism relative to the old staircase for $t\ge2$.

## 2. The same path carries two different integral Gram forms

For each attachment set $M_{v,u}=1$ when new cell $v$ meets old cell $u$; discard zero columns. In the leg case each row meets at most one old cell. There are $2t-1$ touched old cells: the inner corner touches both legs and every other touched cell touches one. Therefore its Gram block is $\operatorname{diag}(2,1,\ldots,1)$ with rank $2t-1$ and cokernel $\mathbf Z/2$.

For the diagonal bands, the $t$ old cells in the last layer each meet two successive cells in the inner new band. The nonzero block of $M$ is the edge-to-vertex incidence matrix of the path on $t+1$ vertices with both incidences positive. Hence
$$
M^\mathsf{T}M=2I+A(P_t),\qquad
\det(M^\mathsf{T}M)=t+1,\qquad
\operatorname{coker}(M^\mathsf{T}M)=\mathbf Z/(t+1).
$$
Alternating row/column signs give $2I-A(P_t)$, the reduced Laplacian of $C_{t+1}$ (for $t=1$, use the two-parallel-edge cycle). The determinant follows by the tridiagonal recurrence. For every $k<t$, the minor in rows $1,\ldots,k$ and columns $2,\ldots,k+1$ has determinant one, proving the claimed Smith form. The leg Gram always drops rank by one mod 2; the band Gram does so exactly when $N$ is odd, since $t+1=N-1$. Even $N$ gives an odd cycle, attaining the degree-two Moore bound $1+2\,\mathrm{diameter}$; odd $N$ gives an even cycle one below that bound. On either parity-preserving rail, the ratio of the two attachment ranks tends to two, although the boundary cell counts agree exactly. The [hypotenuse reflection archive](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/07-reflections/the-hypotenuse-generates-everything.md) studies another parity observable (fixed tile skip); the present invariant is a four-neighbor attachment Gram, not the tournament adjacency or the whole metagraph Hessian.

## 3. A precise $K_5/K_{3,3}$ comparison, and its metric limit

The graph of **free arc positions on the spine vertices** is $G_N=K_N-E(P_N)$. It first becomes nonplanar at $N=7$. Indeed $G_6$ cannot have a $K_{3,3}$ minor: at order six all branch sets would be singletons and the forbidden path edges would force all vertices into one side. Nor can it have a $K_5$ minor: at least four branch sets must be singletons, whereas a clique in $G_6$ is an independent set in the six-path and has size at most three. By the planar minor criterion $G_6$ is planar. In $G_7$ delete vertex 4 and use the two groups $1,2,3$ and $5,6,7$ for a $K_{3,3}$ subgraph. A $K_5$ minor uses branch sets $\{1\},\{4\},\{7\},\{2,5\},\{3,6\}$. A literal $K_5$ needs order nine (the odd spine indices). Consequently first nonplanar orders on the odd/even rails are $7,8$, whereas first literal clique obstructions are $9,10$.

These are two distinct obstruction types, **not planar graph duals of each other**. Spine parity separates a same-parity union of cliques from an opposite-parity bipartite graph; the latter cannot carry an odd cycle at all. And topology is not unit-distance realizability: in the Euclidean plane two distinct centers have at most two common unit neighbors, ruling out a literal $K_{2,3}$, hence $K_{3,3}$, while four mutually unit-distant points are already impossible. This does not rule out subdivisions in unit-distance graphs and says nothing about the upper bound in the [Hadwiger–Nelson problem](https://arxiv.org/abs/1804.02385). The cycle in section 2 is an **integral Gram carrier**, not a claim that all arcs have a planar drawing or unit length.

## 4. One Pythagorean child, and the difference between degree two and branching

Write $d=t+1$, the order of the band Gram's cokernel. Then
$$
(a,b,c)=(2d-1,\,2d(d-1),\,2d(d-1)+1)
$$
is exactly the [consecutive-square balance rail](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/05-knowledge/results/consecutive_power_balance_and_parity_gap_20261209.md), with legs marked odd and even. One increment of $t$ acts on $(a,b,c)$ by the standard Berggren child matrix
$$
\begin{pmatrix}1&-2&2\\2&-1&2\\2&-2&3\end{pmatrix};
$$
on this rail $c=b+1$ is invariant and $a$ increments by two. Thus staircase growth by two runs this **one child operation twice**. This is not the whole ternary tree and does not identify its degree-four undirected branching with the degree-two Gram cycle. The same $N$ parity is recorded by $a\bmod4$: $N$ odd gives $a\equiv3$, and $N$ even gives $a\equiv1$.

For a literal Collatz read, specialize $t=3x$ for an odd positive $x$. The associated cycle has length $3x+1$. Quotient the cycle by its antipodal rotation while its length is even (using multigraph cycles at lengths two and one). The final odd cycle has length $(3x+1)/2^{v_2(3x+1)}$. This realizes the halving part as an actual quotient; the next $3y+1$ step requires rebuilding the carrier. Neither the topology nor its critical group proves termination. The [signed lift archive](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/05-knowledge/results/simplex_tournament_mod18_20261205/METAGRAPH-SIGNED-LIFTS-PYTHAGOREAN.md) gives a separate handedness test, not a way to replace this rebuilding step.

## 5. The power tower: one local repair and one global construction

For consecutive blocks centered at $x$, the signed row is $x^p+\sum_{i=1}^t[(x-i)^p-(x+i)^p]$. At degrees one and two the positive balances are $t(t+1)$ and $2t(t+1)$. At degrees three and four the positive pivots lie strictly between $p\,t(t+1)$ and $p\,t(t+1)+1$; this is part of the [wider proved consecutive-pivot exclusion](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/05-knowledge/results/consecutive_power_balance_and_parity_gap_20261209.md), not a no-go for nonconsecutive powers.

Here is a sparse cubic repair with the requested three-versus-two term count. Put $v=u+1$, $m=12uv$, $a=6u^2-v^2$, $b=6u^2+v^2$ for any positive integer $u$. Then $0<a<b<m$, and $m^2=6(b^2-a^2)$ gives
$$
(m-a)^3+m^3+(m+a)^3=(m-b)^3+(m+b)^3.
$$
The common divisor of its five bases divides $\gcd(12u^2,2v^2)$, hence divides 12 because $u,v$ are coprime. So this gives infinitely many primitive examples after dividing common factors, not just dilations. One familiar-sized separate example is $11^3+12^3+13^3=7^3+17^3$. At degree four a verified unstructured example is $1^4+2^4+13^4+20^4=3^4+17^4+18^4=188578$; not a classification of such quartics.

There is also an exact all-degree **wider** family. For exponent $p$, split the subset sums of $p+1$ independent binary weights $1,2,\ldots,2^p$ by parity of the chosen set. The signed exponential sum is the product $\prod_{j=0}^p(1-e^{2^j z})$, so its moments through $p$ vanish. Delete the even-class zero. This yields positive bases in a surplus-one equality for every power $1,\ldots,p$ simultaneously, with $2^p$ terms versus $2^p-1$. The parity split and the deleted corner are explicit; the width is not the proposed $p+1$ versus $p$. In the stronger simultaneous-moment problem that short width is the ideal minimum: pad the shorter list by zero, and Newton identities would force identical multisets if the longer size were at most $p$. At the ideal width, equality through $p$ is equivalent to the two monic root polynomials (after zero padding) differing only by a nonzero constant. This gives a uniform algebraic test for a truly short tower, not a proof that such a tower exists in every degree or a constraint on single-exponent rows of shorter width.
