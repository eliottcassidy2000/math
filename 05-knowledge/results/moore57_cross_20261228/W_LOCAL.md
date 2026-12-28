# A certificate on eleven cells

**PROVED.** For the ordered data in [the one-leaf test](W.md), put $H=I+R$ as in [the semidefinite argument](W_BOUND.md). Completion is equivalent to positive semidefiniteness of every principal submatrix of $H$ on at most eleven cells. In particular the single bound
$$
                   \lambda_{\min}(R)\ge -1-\frac1{570}
$$
already suffices. The constant is a sufficient bound with no sharpness assertion. The eleven cells are a local Gram test and are not required to lie on any prescribed cycle.

## Preparing local coordinates

Assume the local test passes. Use adjacency here for **nonzero off-diagonal entries of $H$**. Entries on adjacent pairs are $\pm1$. Indeed equality in the two-vector bound $|H_{uv}|\le2$ would make two rows equal up to sign by testing every third cell. The identities
$$
                        HA=J+A,\qquad HB=J+B
$$
exclude this for distinct cells. Cells of equal first label, or of equal second label, are never adjacent.

An anchor will be a connected set of nine cells with distinct first labels. Around any cell $v$ we may choose such a set consisting of $v$ and eight neighbors. Indeed each different first label contributes one to the sum of the entries over that label. Every anchor has rank nine. If its Gram matrix had a null vector, the null relation would extend against each outside cell by testing the ten-cell matrices. This contradicts the independence of its rows of $HA=J+A$.

For an anchor with up to two more cells in its connected component in the sample, the [norm-two argument](W_BOUND.md#integral-vectors-of-squared-norm-two) now applies. Its vectors can be represented as signed pairs $\pm e_i\pm e_j$. Call $\{i,j\}$ the support. Adjacent cells share exactly one endpoint.

### Why an anchor determines the endpoint used

In any such representation the nine anchor supports give a connected multigraph of nine edges, with either ten or nine vertices by rank. With ten vertices it is a tree. Switch coordinate signs to turn its vectors into differences. They generate the integer lattice of coordinate sum zero, with norm-two roots all differences. With nine vertices take a spanning tree and switch signs on it. The remaining vector must be a sum up to sign by independence. The generated lattice is exactly the integer vectors of even coordinate sum. Its norm-two roots are all signed pairs.

These two cases are intrinsic, since their root counts are $10\cdot9$ and $2\cdot9\cdot8$. In either case a change of representation acts on the lattice by an isometry, sending its roots bijectively to roots. It identifies the coordinate positions up to permutation, as follows. On root lines, distinct lines are nonorthogonal exactly when the underlying pairs meet in one endpoint. In the even-sum case the two lines over each pair have identical open neighborhoods and there are no other equal neighborhoods. This follows by choosing a new endpoint outside two different pairs and one endpoint in their symmetric difference. After identifying such twins one has the graph on pairs of a complete graph, adjacent for overlap. Its largest cliques are exactly the stars, since a pairwise intersecting family without a common point is contained in a triangle. This recovers all coordinate positions. After aligning them, in the sum-zero case the signs of all differences are fixed up to simultaneous reversal, by their nonzero inner products. In the even-sum case the spans of the two lines over a pair are its coordinate plane. Intersecting planes recovers coordinate axes, so only coordinate signs remain. Thus representations of the anchor agree after signed coordinate identification.

The inner products with these nine anchor vectors determine the part of any additional signed pair on the anchor coordinates. In the even-sum case the anchor spans that space. In the sum-zero case any ambiguity is a constant vector on ten positions, whereas a difference of two signed pairs occupies at most four. In particular **which endpoint** of an anchor cell is used by a given neighbor is independent of the extension. The same argument records a parallel pair if both endpoints are used.

## Gluing the incidences

Fix a nine-cell star anchor $C_v$ for each $v$. Use its representation to partition the neighbors of $v$ into two groups according to the endpoint used. Either group may be empty. For adjacent $v,u$ let $K(v,u)$ be $v$ together with the entire group containing $u$.

To compare $u$ to another neighbor $z$ of $v$, the assertion $z\in K(v,u)$ is equality of the two endpoints used at $v$. We may first replace $C_v$ by a star anchor containing $u$. If $u$ was absent, replace the neighbor of its first label if present, otherwise replace any neighbor. The union of the two anchors together with $z$ has at most eleven cells. Represent it once and restrict to both anchors. By endpoint uniqueness the comparison is unchanged.

If $z\ne u,v$ lies in $K(v,u)$, it is adjacent to $u$. Indeed their supports meet at the chosen endpoint, and they cannot use the same two endpoints. In the latter case, take the anchor containing $u,v$ and add $z$ and any cell $w$ adjacent to $u$ or $z$. In every such representation $z$ still uses both endpoints of $u$ by the extension property. Their inner products against $w$ agree modulo two. This also holds for all other cells, which contribute zero against both, or for $u,z$ themselves. Their entire rows would agree modulo two, contradicting the two coordinate identities. Hence each group with $v$ is a clique.

Now move the anchor containing $u,v$ from a star around $v$ to one around $u$. Keep $u,v$ throughout. Replace each of the seven other cells by a neighbor of $u$ with the same first label, leaving it in place if already suitable. These intermediate anchors are connected. At each step the union of consecutive anchors together with $z$ has at most eleven cells. The common endpoint at the pair $u,v$ is specified without an orientation. Its use by $z$ is preserved by the same comparison. At the end $z$ belongs to the group of $v$ at $u$. One can change the other seven neighbors to those of any desired star anchor centered at $u$ containing $v$, first replacing unwanted labels by missing labels, then matching representatives. Finally one replacement reaches the fixed $C_u$ if it had to be modified to include $v$, by reversing the first replacement procedure. These comparisons use $z$ as a neighbor of $u$. We conclude $K(v,u)\subseteq K(u,v)$, and symmetry gives equality.

The nontrivial cliques $K(v,u)$ thus partition the edges. Indeed if $z$ belongs to such a clique and differs from $v$, then $K(z,v)=K(v,z)=K(v,u)$. Every pair in the clique therefore selects it. Each cell lies in at most two such cliques, one per group. Add a separate private endpoint for an empty group. Taking cliques and private endpoints as positions realizes cells as edges of a simple graph, with adjacency in $H$ exactly incidence of edges. Two cells cannot share both positions by uniqueness of the selected clique.

For each different first label a cell sees at most two neighbors of that label, one at each position since equal first labels are nonadjacent. Their entries sum to one and are $\pm1$. Thus there is exactly one and its entry is positive. All entries on adjacent pairs are positive, so $H$ is the Gram matrix of the ordinary unsigned edge vectors. This proves global positive semidefiniteness. The [covering argument](W_BOUND.md#a-covering-of-two-consecutive-boolean-levels) gives completion.

## From the local test to a uniform spectral gap

Suppose the local test fails, and take an inclusion-minimal indefinite principal matrix $F$ of order $m\le11$. Its graph of nonzero off-diagonal entries is connected. It has exactly one negative eigenvalue and the others are strictly positive by interlacing with its positive semidefinite deletions and minimality. For strictness, a null vector could be used to cancel one nonzero coordinate of a negative direction while retaining negative quadratic form, contradicting minimality. Thus $\det F\le-1$.

A positive semidefinite connected integral Gram matrix of diagonal two and order $b$ has determinant at most $b+1$. The singular case is automatic. In the independent case the original vectors and the simple roots of the [norm-two proof](W_BOUND.md#integral-vectors-of-squared-norm-two) are both lattice bases, so have the same Gram determinant. On a path it is $b+1$ by the two-term tridiagonal recurrence. For a trivalent tree with arms $i,j,k$ it is
$$
 (i+1)(j+1)(k+1)\left(\frac1{i+1}+\frac1{j+1}+\frac1{k+1}-1\right)
$$
by eliminating each path at the center. Arms $1,1,k$ give four, and $1,2,k$ with $2\le k\le4$ give $5-k$. These exhaust the cases.

For $m\ge7$, deleting any vertex leaves at most four components. Otherwise one neighbor in each of five components and the vertex itself form an indefinite six-cell star, since the sum of squares of its five integer edge entries exceeds four. Write $c_v$ for the number of components after deleting $v$. In a spanning tree the degree of $v$ is at least $c_v$, so $\sum c_v\le 2(m-1)$. The components have total order at most ten. For $c_v=1,2,3,4$ the product of their determinant bounds is at most $11,36,80,144$, respectively, by balancing sizes. Each bound is at most $11+(133/3)(c_v-1)$. Hence the sum of principal minors of order $m-1$ is at most
$$
                    11m+(133/3)(m-2)\le520 .
$$
For $m\le6$, the cruder $m2^{m-1}$ by the Gram determinant bound suffices.

At $t=1/570$ use the expansion in principal minors, bounding those of order $m-j$ for $j\ge2$ by $2^{m-j}$. Then
$$
 \det(F+tI)
 \le -1+520t+\sum_{j=2}^{11}\binom{11}j 2^{11-j}t^j
 < 0 .
$$
The positive terms sum to less than $0.9992$ by rational arithmetic. Thus $H$ cannot have least eigenvalue at least $-1/570$, proving the stated threshold.
