# Thirty arbitrary matching deletions still leave alternating holonomy

**PROVED, conditional on existence.** In the [rooted setting](HOLONOMY.md) delete any set of at most 30 unordered branch matchings. The closed transports of the remaining matchings still generate $A_{56}$ or $S_{56}$. There is no restriction on which branches the deletions touch.

An equivalent consequence for real subspaces is that any marking of the 57 branches by sum-zero subspaces of one common dimension from 1 through 54 must break at least 31 matchings. Indeed, the closed group of unbroken transports preserves the mark at the base branch. A doubly transitive group has no proper nonzero invariant subspace on contrasts, by applying its two-dimensional commutant to the orthogonal projection. Conversely a failure of double transitivity here would give a regular undirected graph as below and therefore an invariant proper eigenspace on contrasts.

## Retain a binary side condition

Use the matrices $P_{ij}$ of [the holonomy proof](HOLONOMY.md). The branch graph is connected after the deletions since a nonempty proper cut of $K_{57}$ has at least 56 edges. Among the 57 branches there are two with at most one deletion each, by the degree sum. Between these branches at least 54 of the 56 sharp routes survive. On identifying their slots via any retained path, each orbit of the remaining holonomy has at least 54 elements. The group is transitive.

Suppose this group is not doubly transitive. It cannot be transitive on unordered pairs either. Otherwise its orbits on ordered distinct pairs would give a tournament of constant outdegree $55/2$. Pick one orbit on unordered pairs at the base branch and transport this graph using retained paths. The adjacency matrices $T_i$ on the branches are well-defined, symmetric, binary, regular of the same degree and neither empty nor complete. Call $ij$ broken when $T_i\ne P_{ij}T_j P_{ji}$. All broken edges are deleted. At least one edge is broken since the full holonomy contains $A_{56}$.

Let $A=(P_{ij})$ and $T=\operatorname{diag}(T_i)$. Put $C=AT-TA$. Its entries are blocks $C_{ij}=P_{ij}T_j-T_iP_{ij}$ supported precisely at oriented broken edges. These blocks have zero row and column sums. On the direct sum of sum-zero spaces, $A^2+A=56I$, hence $C^*=-C$ and
$$
 AC+CA=-C .
$$
The latter equation holds on all slots as well, since $C$ kills branch constants and $A$ preserves them.

Let $B$ be the set of branches incident to breaks and $t=|B|$. The [signed commutator inequality](../../../research/weil-moore57-commutator-excludes-30-broken-all-affected.md#a-transfer-inequality-for-isolated-broken-pairs) excludes $t=57$. Its proof in that section uses only the support, skew-adjointness, the displayed equation on contrasts, and sharp routes for $A$. In particular it applies to $C$ here, without requiring $T$ to be a projection.

## A star identity

Fix $j\in B$, with broken neighbors $K$ and $d=|K|$. For a vector $v$ on its slots set $w_k=C_{kj}v$ for $k\in K$. For each $i\notin B$ the commutator identity gives
$$
 \sum_{k\in K} P_{ik} w_k=0 .
$$
For each pair $k<l$ in $K$, call a route $R$ from $k$ to $l$ internal if direct or via $B\setminus\{k,l\}$. Then
$$
 \sum_{k<l\text{ in }K}\ \sum_{R\text{ internal}}\|R w_k-w_l\|^2
   =\bigl(d(t-1)-56\bigr)\sum_{k\in K}\|w_k\|^2 .
$$
Indeed the $t-1$ routes for each pair give $(d-1)(t-1)$ copies of each squared norm. Across all 56 routes the cross inner products sum to zero since all $w_k$ are centered. For each external branch $i$ its cross inner products sum over the pairs to minus half the sum of squared norms, by the preceding equation. Subtracting those $57-t$ contributions gives the identity.

Taking some $v$ with a nonzero image shows $d(t-1)\ge56$. The integer conditions $2\le t\le56$, $\lceil56/(t-1)\rceil<t$ and $t\lceil56/(t-1)\rceil\le60$ give $t\in\{15,20,29,30\}$. At 29 or 30 at least one branch has broken degree two. At 15 and 20 the broken graph on $B$ is respectively 4-regular and 3-regular.

## Two neighbors

For $t=29,30$ let $k,l$ be the two broken neighbors of $j$. For every $i\notin B$,
$$
 P_{li}P_{ik}C_{kj}=-C_{lj}.
$$
Every row of $C_{kj}$ thus occurs at least 27 times in $-C_{lj}$ since the images of its slot are distinct. There are at most two row types, whose weighted sum vanishes. Thus the rank is at most one. But $P_{jk} C_{kj}$ is a nonzero symmetric difference of two adjacency matrices, with trace zero. Its rank is at least two.

## Three neighbors

At $t=20$ let $v$ be a coordinate vector with some $w_k\ne0$. The three $w$'s are balanced ternary vectors with entries in $\{-1,0,1\}$. At each of the 37 external branches their transported values at each slot are either all zero or a permutation of $(1,-1,0)$. If one vector vanished, a fixed nonzero of another would require 37 distinct entries of opposite sign in the third, impossible by balance. All three are nonzero.

Let $n_a$ count the positive entries of vector $a$ and therefore also its negative entries. Fixing a positive entry of one vector, its 37 partner entries in either of the others are distinct slots avoiding the positive sign. Thus $n_a\le19$ for each vector. Moreover exactly one partner per route is negative, hence the two other counts sum to at least 37. Each count is therefore at least 18 and at most one is 18. There are at most two nonzeros at each slot of any transported triple, so $2\sum n_a\le112$. The counts must be $18,19,19$, and there must be exactly two nonzeros at every slot of every external branch.

Now fix a zero in a vector of count 19. Its 37 distinct partner slots in the vector of count 18 must all be nonzero. That vector has only 36 nonzeros.

## Four neighbors

At $t=15$ the star identity has zero right-hand side at every branch in $B$. Consequently for any two broken neighbors $k,l$ of $j$ and any internal route $R$ from $k$ to $l$,
$$
 R C_{kj}=C_{lj}.
$$
Using the route via $j$ shows that
$$
 D_j=P_{jk} C_{kj}=T_j-P_{jk}T_k P_{kj}
$$
is independent of the broken neighbor $k$. It is nonzero and $\operatorname{tr}(T_j D_j)=\|D_j\|_F^2/2>0$ since the two transported graphs have the same Frobenius norm. For a broken edge $jk$, $P_{jk}D_kP_{kj}=-D_j$. In particular the sign of
$\operatorname{tr}(T_iP_{ik}D_kP_{ki})$ for $i\in B\setminus\{k\}$ is negative for a broken edge $ik$ and positive for an unbroken one.

For the two neighbors $k,l$ above, $R P_{kj}D_j=P_{lj}D_j$. Since $D_j$ is symmetric, $R P_{kj}$ and $P_{lj}$ agree on its image and conjugate it to the same matrix. Hence $R D_k R^*=D_l$. The direct route shows $kl$ is unbroken. The route via any third branch $i\in B$ gives identical transports of $D_k,D_l$ at $i$, so $ik$ and $il$ have the same broken status.

Thus every two broken neighbors of a branch have identical broken neighborhoods. Each connected component on $B$ is $K_{4,4}$, since the four neighbors of a vertex see the same four vertices and all degrees are four. This cannot partition 15 vertices.

These contradictions give double transitivity. The [degree-56 catalogue reduction](HOLONOMY.md#from-the-graph-to-the-even-gewirtz-case) now gives $A_{56}$ or $S_{56}$ for the retained group, as claimed. The number 30 is a guaranteed tolerance, with no assertion of optimality.
