# The alternating or symmetric choice is coupled across roots

**PROVED conditional on existence.** The group at a specified root is detected by the parities of the boundary returns of actual pentagons through it. Moreover the signs at all roots together lie in an explicit binary space of dimension 2,628,080 before local reorderings. This comes from reading each matching equation as a Latin square **in three directions**, two of which change the root. The last section exhibits surviving sign assignments of both types, so this linear condition alone cannot give nonexistence.

## Count odd boundary returns through one wedge

Let $G$ have adjacency $A$ and degree $d=57$. The following parity calculation works also at $d=3,7$. Use $m=d-1$ and $\eta=\binom m2\bmod2$. Order each full neighborhood $N(i)$ once and for all. For nonadjacent distinct $i,j$ let $o$ be their common neighbor. The bijection $L_{ij}:N(i)\to N(j)$ fixes $o$ and uses the matching on the remaining $m$ labels. Write $s_{ij}=s_{ji}$ for its parity in $\mathbb F_2$, with 1 denoting odd. Put $s=0$ on edges and the diagonal.

For each directed edge $(o,i)$ set $D_{oi}=\sum_{k\in N(o)}s_{ik}$ and on each wedge set
$$
 b^o_{ij}=s_{ij}+D_{oi}+D_{oj}.
$$
This is the sign matrix on the branches at $o$ with every row sum zero, since $d$ is odd. It is independent of the ordering choices, which add a cut to the original signs. All triangle signs at $o$ are zero iff the off-diagonal signs are a cut, equivalently $b^o=0$. By [the rooted group theorem](../moore57_eleven_20261227/HOLONOMY.md) this distinguishes $A_{56}$ from $S_{56}$.

For each pentagon $C$ let $\sigma_C$ be the [boundary return](../moore57_eleven_20261227/JORDAN.md) on $d-2$ outside neighbors, formed in pentagram order. Then
$$
 \boxed{\quad b^o_{ij}=\eta+\sum_{C\supset i,o,j} \operatorname{parity}(\sigma_C).\quad} \tag{1}
$$
Here the sum is over the $m$ pentagons containing the two edges $io,oj$. Thus in degree 57 the group is alternating exactly when every such wedge at the root has an even number of odd boundary returns. In the symmetric case at least three wedges have odd totals, since the graph of the $b^o$ entries has even degrees.

**Proof.** The matching identity for branches $i,j$ gives a Latin square. Its rows are $x\in N(i)\setminus\{o\}$, its symbols are $y\in N(j)\setminus\{o\}$ and its columns are the direct route or a route via one of the $d-2$ other branches. Every route is a permutation and every row hits each symbol exactly once. All orders are immaterial for products of line signs since $m$ is even.

The sum of the parities of the column permutations is $b^o_{ij}$. Indeed, the direct column gives $s_{ij}$ and the others give $s_{ik}+s_{kj}$, with deletion of the common label $o$ making an ordering correction repeated $m$ times.

For fixed $x$ put $y=L_{ij}x$. Label the columns by $N(o)\setminus\{i\}$ with $j$ the direct route. The row map is precisely
$$
 N(o)\xrightarrow{L_{ox}}N(x)\xrightarrow{L_{xj}}N(j)
$$
after deleting $i$ at the source and $o$ at the target. Indeed $j$ goes to $y$ then stays there. Every other allowed $k$ goes to the neighbor of $x$ in branch $k$, then to its matching neighbor in branch $j$. Thus the total row parity is $\sum_x(s_{ox}+s_{xj})$, again with constant deletion corrections cancelling. Reversing the roles of $i,j$ reads the symbol permutations, contributing $\sum_y(s_{oy}+s_{yi})$.

The sum of the three Latin parities is $\eta$. To see this, on the $m^2$ triples (row, column, symbol) change ordered coordinates successively from the first two to the last two to the last and first and back. Each change swaps a square array, paying $\binom m2$ transpositions, then permutes within lines using the appropriate Latin permutations or inverses. Their composition is identity.

Finally the five diagonal transports around $C=(o,i,x,y,j)$ exchange the two internal neighbors of $o$ and act by $\sigma_C$ on the others. The parity of the latter is therefore $1+s_{ox}+s_{yi}+s_{xj}+s_{yo}+s_{ij}$. Sum over all $m$ matched pairs. The constant and $s_{ij}$ cancel and the remaining terms are the row and symbol sums. This proves (1).

## A single binary matrix for all roots

Extend the nonedge signs to a symmetric zero-diagonal matrix $T$ by putting $T_{oi}=D_{oi}+D_{io}$ on edges. The same identities become
$$
 \boxed{AT+TA+T=\eta(J+I+A)}\qquad\text{over }\mathbb F_2. \tag{2}
$$
On a nonedge $ij$ the edge entries in $AT+TA$ come only from the common neighbor $o$. Substituting the definition gives exactly the Latin identity above. On an edge the contributions of nonedges sum to $D_{oi}+D_{io}$ by triangle exclusion. The diagonal vanishes by symmetry. Conversely the edge equations force precisely this extension of any nonedge data.

For degree 57, $\eta=0$. There are 5,187,000 nonedge entries before imposing (2), one for each unordered wedge. Here is the entire solution space of the homogeneous linear test.

* Over $\mathbb F_2$, $A^2=A+J$ and $A^3=A$. Thus $P=A^2$ is a symmetric idempotent. The orthogonal summands $U=\ker P$, $V=\operatorname{im}P$ have dimensions 1,520 and 1,730. Indeed reducing the integral characteristic polynomial with eigenvalues $57,7,-8$ and multiplicities $1,1729,1520$ gives these generalized dimensions. On $U$ the adjacency vanishes, and on $V$ it equals $I+J$.
* Applying $Z\mapsto AZ+ZA$ twice to $T$ gives $PT+TP=T$. Thus $T$ has only cross blocks between $U$ and $V$. Equation (2) now says the block $U\to V$ lands in $V\cap\mathbf1^\perp$ and its transpose kills $\mathbf1$. Here $\mathbf1\in V$, and $V$ is nondegenerate, so the target has dimension 1,729.
* Conversely choose **any** map $U\to V\cap\mathbf1^\perp$ and its adjoint on the reverse block. The resulting symmetric $T$ has zero diagonal since its self-pairings are twice a cross term. It satisfies (2). Hence the dimension is $1520\cdot1729=2{,}628{,}080$. Reorderings of neighborhoods add arbitrary cuts on nonedges. The complement is connected, so these use 3,249 dimensions, leaving **2,624,831**.

This describes the linear equations, without asserting that the resulting signs are realized by actual permutations.

## Every leaf distinguishes the groups, with a gap of 56

At any root choose branch 0 and a leaf $x$ there. Consider the **83,160 leaf pentagons** through $x$ and their permutations of the other 55 slots as in [the one-leaf theorem](../moore57_eleven_20261227/PENTAGONS.md). These are different from the boundary returns in (1).

* If the rooted group is $A_{56}$, all these pentagon permutations are even and they generate $A_{55}$.
* If the rooted group is $S_{56}$, **at least 56 of them are odd**, at every choice of $x$. They generate $S_{55}$.

In particular the one-leaf group cannot drop from symmetric to alternating. The statements persist with the same group after discarding any 19 pentagons, using the earlier deletion theorem.

**Proof.** Normalize all matchings to branch 0 to identity, and write $\epsilon_{ij}=\det P_{ij}$ on the other 56 branches, with $P_{ij}$ going from $j$ to $i$. Restore only $x$ in branch 0 and use the depth-two spanning tree from the one-leaf theorem. At each slot $a$ in branch $i\ne0$ let $w_i(a)$ be the product of matching signs along its tree path from $x$. These 56-entry sign vectors take value $+1$ at the first-level slot and have, at their other slots, one copy of every $\epsilon_{ij}$ for $j\ne0,i$.

For each pair of remaining branches put
$$
 c_{ij}=\#\{a:w_i(P_{ij}a)\ne\epsilon_{ij} w_j(a)\}.
$$
Tree edges contribute nothing. Each discrepant edge closes an odd fundamental pentagon, once each. Thus $q=\sum_{i<j}c_{ij}$ is exactly the count in question. Write $r_i$ for the number of negatives in $w_i$. Then $c_{ij}\equiv r_i+r_j\bmod2$, since the length is even. Also $\sum r_i$ is even by symmetry, so $q$ is even.

Suppose $q<56$. Two different parities among the $r_i$ would cost at least 55 discrepancies by the minimum cut of the complete graph, hence at least 56 by parity. Thus each $c_{ij}$ is even. At most 27 pairs have positive cost. Call a branch untouched if it meets none of those pairs. There are at least two.

For two untouched branches all direct and two-step routes avoiding 0 transport the sign lines to one another. These 55 matrices sum to $J-I$, since the omitted route through 0 is identity. Hence $(J-I)^2$ preserves each untouched line. Its two eigenspaces are the constants and contrasts. The unbroken pairs connect all 56 branches, so either all words are constant or all are balanced. In the constant case all are positive, so every $\epsilon_{ij}=1$ and the root is alternating.

In the balanced case the untouched branches have the same line since $J-I$ acts as minus identity on contrasts. Assign that line also to branch 0. Count the matchings that fail to carry lines, either orientation allowed. There are at most $b\le27$ such failures off 0, each of positive cost. An untouched branch has no failure even to 0. Let $u$ count nonzero branches incident to a failure anywhere, and $t$ count affected branches including 0 if affected. There are at least $57-t\ge2$ clean branches. By [the balanced split theorem](MATCH.md), $52\le b+u$, so $u\ge25$. Also $u\le54$.

Every affected branch has failed degree at least two by the clean-branch commutator. Suppose there is one of degree two among the $u$ nonzero branches. Then $t\ge43$ by [row repetition](MATCH.md#balanced-halves-with-a-clean-branch), so $u\ge42$. Let $a$ count the degree-two branches among those $u$. Since each has at most one failure to 0, $2b\ge 2u-a$. Thus at least $a/2\ge u-b$ different failures off 0 touch a degree-two branch.

Each such failure costs at least four. Indeed, at the degree-two endpoint the commutator forces every row type of the difference of the two sign projections to occur at least $57-t\ge2$ times. Its four row types distinguish the two signs in each of the agreement and disagreement classes. Both classes therefore have size at least four, whichever orientation is chosen. Counting an extra two per such edge gives $q\ge2b+2(u-b)=2u\ge84$, impossible.

Thus all $u$ nonzero affected branches have degree at least three. If one has degree three the [cubic obstruction](MATCH.md#a-cubic-vertex-requires-at-least-39-affected-branches) gives $t\ge39$ and $b\ge u\ge38$. Otherwise $2b\ge3u\ge75$. Both exceed the budget. This proves the gap. The earlier one-leaf theorem provides the alternating subgroup, so the presence of any odd generator determines the full group.

## Where the linear test stops

The zero assignment passes (2). There are mixed solutions too. Choose distinct nonadjacent $i,j$, put $e=e_i+e_j$, and set
$$
 T=e(Ae)^\top+(Ae)e^\top .
$$
This satisfies (2) since $A^2e=Ae$. At a root adjacent to just one of $i,j$, the two vectors restrict to different unit vectors on the neighborhood. The second one selects the unique common neighbor of the root and the far endpoint. Thus the local sign graph has a single edge before normalization and is not a cut. At their common neighbor $Ae$ restricts to zero by triangle exclusion, and at roots seeing neither endpoint $e$ restricts to zero. This solution gives the symmetric bit at exactly 112 roots. It illustrates the lost information in (2), without claiming a realization by actual matchings.

[Exact check](check_overlap.py) · [output](check_overlap.out). In degrees 3 and 7 the script checks the wedge identity at every wedge, including the nonzero $\eta$, by actually multiplying the five transports. For comparison $H$ in the receipt is the pentagon-by-wedge binary incidence matrix and $K$ sends edge bits to their pentagon sums summed again over each wedge. Their ranks are reported only for these two controls.
