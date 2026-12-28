# Four parallel classes are forced by the uncolored lines

**PROVED.** Take 53 branches with 56 leaves each and reciprocal perfect matchings between each pair. Write $L$ for the adjacency matrix on the leaves and require girth at least five. In $M$ join leaves in different branches if no route of length one or two in $L$ connects them.

> The exterior extends to a rooted degree-57 Moore graph **if and only if** the edges of $M$ partition into 224 cliques of size 53. No grouping of the cliques is assumed.

Call these cliques lines. The erased adjacency and all four classes of lines are explicit integer expressions in the exterior and the line incidence matrix. This removes the parallel-class hypothesis in [the previous recovery theorem](../moore57_local_20261227/EXTERIOR.md). That theorem's local recognition bound for the lines themselves uses no class labels. The present implication does not assert that any such exterior exists.

The argument works at degree $q+1$, with $r\ge2$ missing branches and $h=q+1-r$ retained ones, provided
$$
                          h-1>r^2(r-1).
$$
For $q=56,r=4$ this reads $52>48$. We use real or integer matrices until the final modular observation. All occurrences of $J$ denote all-ones matrices of the dimensions indicated by the equation.

## 1. A sum over four lines recovers the missing neighbors

Necessity follows by taking the $h$ exterior neighbors of each erased leaf. For sufficiency assume just an edge partition into lines. Each line has one leaf in each retained branch, and distinct lines meet at most once. Every leaf misses $r$ destinations in each other branch, so lies on $r$ lines. The number of lines is $qr$.

Write $N$ for the leaves-by-lines incidence matrix, $B$ for adjacency of **disjoint** lines, $K=N^tN$ and $P_h=I_h\otimes J_q$. Counting short routes and intersections gives
$$
 L^2+L+NN^t=qI+J-P_h,\qquad K=(h-1)I+J-B.
$$
The first identity implies $NN^t$ commutes with $L$, since every matching block has unit row and column sums. Define
$$
 A=J-N-LN,\qquad C=N^t A .
$$
A leaf cannot be adjacent to two members of one line or be on a line and adjacent to another member. Thus $A$ is binary, with $w=r(r-1)$ ones per row and $r-1$ ones in each retained branch per column. Also $C=hJ-K-N^tLN$ is symmetric. Its entry $C_{ji}$ counts how many leaves on line $j$ belong to the support of $A_{*,i}$.

Commuting $NN^t$ past $I+L$ gives the crucial identity
$$
                NC=NN^tA=AK=(h-1)A+wJ-AB.                     \tag{1}
$$
Here $NN^t$ and $K$ have common row sum $hr$, so the constant terms agree. For a leaf $x$ and line $i$ the left side sums $C_{ji}$ over the $r$ lines $j$ through $x$. Since $0\le AB\le wJ$, this sum is at most $w$ when $A_{xi}=0$ and lies in $[h-1,h-1+w]$ when $A_{xi}=1$.

Consequently **any count above $w$ equals $h$**. Even one leaf outside the support on line $j$ would force $C_{ji}\le w$. Conversely every leaf in the support lies on a line with count above $w$, as $rw<h-1$. There is only one such line through that leaf since $2h>h-1+w$. Numerically the sum is at most 12 outside the support and at least 52 inside, while four partial lines contribute at most 48. Every support therefore splits into $r-1$ whole disjoint lines.

Set
$$
                        D_{ji}=[C_{ji}=h].
$$
We now have a symmetric binary matrix of degree $r-1$ with zero diagonal, and $ND=A$. We have recovered all internal edges **before naming any class**.

## 2. The residual equation recovers the equivalence relation

Define
$$
              P=qI+J-K-D-D^2=rI+B-D-D^2.                       \tag{2}
$$
It is symmetric integral with diagonal one and row sum $q$. Moreover
$$
                                NP=J.
$$
Indeed $LA=NK-qN$ by the exterior identity and $P_hN=J$, while $ND=A$ and $LN=J-N-A$ give $LA=(r-1)J-ND-ND^2$. Equating the expressions proves the claim using $NJ=rJ$.

Here is a counting proof that $P$ is a partition matrix. Off-diagonal entries are at most one. In a column, total negative mass is at most $(r-1)^2$, the off-diagonal sum of $D+D^2$. Thus at most $q+(r-1)^2$ entries are positive. If the coefficient on line $j$ were negative, each leaf on that line would need at least two positive lines through it to realize $NP=J$. No other line meets $j$ twice. This requires at least $2h$ positives, exceeding $q+(r-1)^2=h+r(r-1)$.

Every column of $P$ therefore names $q$ lines partitioning the leaves, including the line indexing that column. Two such families sharing a line lie inside its closed neighborhood in $B$, of size $qr-h(r-1)=q+(r-1)^2$. Hence at most $(r-1)^2$ lines of the second family are absent from the first. A line peculiar to the first would need $h$ distinct intersections with those few lines to be covered by the second. This is impossible. The families coincide or are disjoint, giving exactly $r$ parallel classes.

There is also a spectral proof. The image of $P$ perpendicular to the constants lies in $\ker N$. On this image the quadratic form of $P$ agrees with that of $qI-D-D^2$, bounded below by $(q-r(r-1))I>0$. On constants $P$ acts by $q$. Thus $P$ is positive semidefinite and is the Gram matrix of unit vectors. Its integral entries belong to $\{-1,0,1\}$. Opposite vectors are impossible because all row sums equal $q>0$. Equal vectors give the classes.

## 3. The full graph and the field reading

A pair of distinct lines in the same class has $P_{ij}=B_{ij}=1$, so $(D+D^2)_{ij}=0$. No internal edge stays in a class and no two of its members share a neighbor. Since $D$ is $(r-1)$-regular, every other class gets exactly one neighbor. The off-diagonal blocks of $D$ are therefore perfect matchings. Each class partitions the exterior, so $N$ also has permutation blocks. The exterior identity, $ND=J-N-LN$ and (2) now give
$$
 X=\begin{pmatrix}L&N\\N^t&D\end{pmatrix},
 \qquad X^2+X=qI+J-\operatorname{diag}(P_h,P).
$$
Adjoining the branch parents and the root gives girth at least five and diameter two by the short-route counts.

In degree 57 the entire line-intersection test for internal edges survives reduction modulo 71. Every entry of $C$ lies in $\{0,\ldots,12,53\}$ and every entry of $NC$ lies in $[0,12]\cup[52,64]$, all below 71. One may use the polynomial selector
$$
              D=\prod_{a=0}^{12}\frac{C-a}{53-a}
              \quad\text{entrywise in }\mathbb F_{71}.
$$
Then (2) reads off the four class indicators over the same field. The proof uses the integer bounds before reduction. A field identity alone cannot order residues. The exact counts explain why the class labels are available for local exchanges without guessing a four-branch chart.
