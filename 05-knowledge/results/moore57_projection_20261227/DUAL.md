# A gap for binary projectors

**PROVED.** In the [four-star completion problem](../moore57_six_20261227/PROJECTOR.md) one can replace the real rank-1,452 choice by a finite binary subspace search with one total-weight test. Even a candidate with up to **56 surplus edges** passes all the way to a Moore graph. In fact every noncompletion in this search has at least **58** surplus edges. The proof uses the positions of the extra routes, including repeated contacts with the same branch.

This is a gap theorem. Existence of a candidate in the permitted range is **OPEN**.

## The finite search

Use all 3,250 vertices and the standard dot product over $\mathbb F_2$. Let $S$ consist of the root, all 57 parents and the four selected branches. The adjacency columns $a_s$ are known there. Write $\mathbf1$ for the all-ones column and $J$ for the all-ones matrix. Put
$$
 E_0=\langle e_s+\mathbf1+a_s:s\in S\rangle,\qquad
 F_0=\langle\mathbf1+a_s:s\in S\rangle .
$$
Search for a nondegenerate subspace $E$ of dimension 1,520 with
$E_0\subset E\subset F_0^\perp$. In particular $E_0\cap F_0$ must vanish. The sum of the $F_0$ generators at the root and parents is $\mathbf1$, so $E$ is even. For a basis matrix $U$ with columns spanning $E$, set
$$
 P=U(U^tU)^{-1}U^t,\qquad A=I+J+P .
$$
Read $A$ as bits. Discard any nonzero within-branch block of $A$. Test whether its undirected edge count is at most $92,625+56$.

Indeed $P$ is an orthogonal projector with zero diagonal, since $P_{ii}=\langle Pe_i,Pe_i\rangle$. The prescribed columns follow from $e_s=(e_s+\mathbf1+a_s)+(\mathbf1+a_s)$. The symmetric hollow matrix $A$ satisfies $A^2+A=J$ modulo two. Conversely a Moore graph supplies exactly such a projector by the [binary code calculation](../moore57_branch_rank_and_binary_code_20261201/README.md#b-a-binary-code-whose-minimum-words-must-be-the-neighborhoods). The search can use the quotient $F_0^\perp/E_0$. Its dimension is $2968-r$, where $r$ is the binary rank of the fixed cross block of $P$ from $S$ to its complement. Indeed $E_0+F_0$ contains all the $S$ coordinate vectors and projects onto that cross image.

## Counting the excess over the integers

From here use only the binary route congruence, symmetry, the root and parent columns and the zero within-branch blocks. Every leaf sees an odd number of vertices in every other branch by its route count to the corresponding parent. Write $1+2e_{ty}$ for this number from leaf $y$ to branch $t$, with $e_{ty}=0$ on its own branch. Write $57+2d_y$ for its degree, so $d_y=\sum_t e_{ty}$. Root and parents have $d=0$. The surplus edge count is
$$
 D=\sum_y d_y=\sum_t m_t,\qquad m_t=\sum_{y\in t}d_y=\sum_y e_{ty}.
$$
The last equality counts each rectangular block in both directions. In particular $D$ is even.

Call a positive-$d$ vertex bad and the others good. Let $B$ denote the set of bad vertices, $n=|B|$, and let $b$ count branches containing bad vertices. Each positive $m_t$ is at least two. Indeed the number of leaves simultaneously adjacent to two different vertices of $t$ is even, since the parent already provides one route. Any column with three or more contacts there thus needs a second such column. In particular $2b\le D$.

Set $H=(A^2+A-56I-J)/2$ over the integers. It is symmetric and entrywise nonnegative, with diagonal $d$. We have
$$
 H\mathbf1=(A+58I)d,\qquad (AH-HA)_{ij}=d_j-d_i.
$$
For any good vertex $x$,
$$
 \sum_{v\in t} H_{xv}=\sum_{y\sim x} e_{ty}. \tag{1}
$$
Here and below $e_{ty}=0$ for nonleaves. To see (1), apply the commutator at the parent of $t$ and $x$, using that the parent's $H$ row is $e_{t,\cdot}$ and the root's is zero.

## When two good vertices have extra routes

Let $X$ be the good vertices with a positive $H$ entry against another good vertex, and $W$ the other good vertices. The parents and root belong to $W$. Equation (1) shows that $X$ lies in the $b$ affected branches. Any two distinct vertices have at most one common neighbor in $W$. Two such neighbors would share two routes, giving a positive $H$ entry between them. More generally a common neighbor in $W$ precludes a second good common neighbor.

If $p\in W$ sees a bad vertex, then
$$
 \sum_{y\sim p}d_y\ge2. \tag{2}
$$
Otherwise $p$ has just one bad neighbor $y$ with $d_y=1$ and its entire $H$ row consists of a single unit at some bad $v$. By (1), $v\ne y$. Hence $p,v$ are nonadjacent with three common neighbors, including at least two good ones $u,w$. Those two share both $p$ and $v$. They cannot be adjacent since a triangle with $p$ would give $H_{pu}>0$. Route parity therefore requires a third common neighbor $z$. Now $p,z$ share $u,w$, so $H_{pz}>0$, impossible.

Suppose $X\ne\varnothing$ and take $x\in X$ minimizing $h=|N(x)\cap B|$. It is positive by the row-sum identity. Choose $z\in X$ with $H_{xz}>0$. For every $p\in W\cap N(z)$ the commutator at $p,x$ gives
$$
 0<H_{zx}\le\sum_{v\sim x} H_{pv}=\sum_{v\in B\cap N(x)}H_{pv}.
$$
Thus $p$ sees some bad vertex, with an excess into one of the $h$ branches containing a bad neighbor of $x$, by (1). Different $p$ use distinct bad vertices as $z$ and any such vertex have at most one common neighbor in $W$. There are at least $58-b$ such $p$ because $z$ has only one contact in each other affected branch. Therefore
$$
 D\ge58-b+2(b-h).
$$
Furthermore, by (2) their disjoint sets of bad neighbors cost at least $2(58-b)$ units of $D$. None of those neighbors is adjacent to $z$, by triangle exclusion at the good pair $p,z$. Hence $D\ge2(58-b)+h$.

For $D\le60$ these inequalities force $b\ge29$ and simultaneously $h\ge(b-2)/2$ and $h\le2b-56\le4$, a contradiction.

## When all good pairs are exact

Assume $D>0$ and $X=\varnothing$. For bad $y\in t$ let $k_y$ be its number of bad neighbors. Every good neighbor $p$ of $y$ sees another bad vertex. Indeed $H_{pv}>0$ for some bad $v$ by the row sum. If $y$ were the only bad neighbor then $v\ne y$ by (1), and $p,v$ would have three or more common neighbors, at least two good.

For each such $p$ there are two possibilities.

* Another bad neighbor of $p$ is nonadjacent to $y$. There are at most $n-1-k_y$ such $p$, since a pair of bad vertices has at most one common good neighbor.
* All the other bad neighbors of $p$ are adjacent to $y$. The triangle through each of them gives $H_{pv}>0$ for **every** bad neighbor $v$ of $p$, including $y$. If all of those neighbors except possibly $y$ have $d_v=1$, then at least one unit from $y$ must be allocated to the branch of a bad neighbor of $p$. Indeed (1) assigns $d_y$ units from $y$ and just one unit from each of the other bad neighbors. Without such an allocation from $y$, those units cannot supply the indicated positive entries. This receiving branch is not $t$. Thus there is a bad neighbor $v$ of both $y$ and $p$ in a branch where $y$ has excess. There are at most $3d_y$ possibilities for $v$, since $1+2e\le 3e$ whenever $e>0$. Different $p$ use different $v$. In the remaining case some bad neighbor $w\ne y$ of $p$ has $d_w>1$. These witnesses are also distinct across $p$, so this case occurs at most $D-n-(d_y-1)$ times.

Consequently
$$
 57+2d_y-k_y
 \le n-1-k_y+3d_y+D-n-(d_y-1),
$$
giving $D\ge57$. Evenness proves the claimed gap. If $D=0$, the row-sum identity gives $H=0$, hence the exact integer Moore equation. This proves both directions of the test.

## A larger gap when good pairs fail

For the case $X\ne\varnothing$ the [integer checker](check_dual.py) sharpens the estimate above to $D\ge76$. Keep the minimizing $x$ from that proof. Write $g=|N(x)\cap X|$, $p=57-h-g$, $m=\sum_{v\sim x}d_v$. The $p$ neighbors in $W$ each see a bad vertex by the same commutator argument with $x,z$ interchanged. Their sets of bad neighbors are disjoint and avoid all $h$ bad neighbors of $x$. Thus $2p+m\le D$ and $p+h\le n$. Also $m\ge h$ and $m+n-h\le D$.

Count the direct and two-step routes from $x$ to $B$. There are at least $h+p+gh=57+(h-1)g$, since every neighbor in $X$ sees at least $h$ bad vertices. The number is $n+2\sum_{v\in B}H_{xv}\le n+2(m-1)$, since at least one unit goes to $X$. Finally $h+g\le b-1$. These inequalities, $D\ge58-b+2(b-h)$, $2b\le D$, and $b\le n\le D$ exclude all even $D\le74$ by a short loop. Thus in the range from 58 through 74 surplus edges every good pair must already be exact. No attainment at either boundary is asserted.

Run `python3 -B check_dual.py` in this directory. The loop considers integer parameter tuples only. It does not enumerate projectors or graphs.
