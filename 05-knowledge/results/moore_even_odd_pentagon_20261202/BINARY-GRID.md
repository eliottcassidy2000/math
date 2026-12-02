# A Moore edge grid remembers its axes in binary route parity

**PROVED, conditional on the given Moore graph where one is assumed.** The binary image of the direct-plus-two-step route matrix of a degree-57 Moore edge grid has dimension 110. Its 3,136 minimum words recover the grid's row and column lines without their labels. There is an exact construction converse from route parity and one integer degree moment. An explicit switch preserves the *entire* binary route matrix while violating the degree condition. All observables here use undirected edges.

## The image and its minimum shell

Fix an edge $uv$ in a diameter-two Moore graph of odd degree $m+1$. Its two sets of $m$ other neighbors give row and column labels. A row head and a column head have one common neighbor, the cell labeled by that pair. These are the $m^2$ vertices of the [edge grid](../nested_moore_shells_edge_grid_20261126/README.md). Write $X$ for their induced adjacency matrix, of degree $m-1$, and $R,C$ for the same-row and same-column matrices, including their diagonals. Each cell has one neighbor in every other row and every other column. For distinct cells on a common line the unique two-step route goes through their common head. For cells sharing neither coordinate their direct edge or unique midpoint is in the grid. Consequently
$$
       X^2+X=mI+J-R-C\quad\text{over the integers},\qquad
       N=X^2+X=J+R+C\quad\text{over }\mathbb F_2 .
$$

If an input array has row parities $r_i$, column parities $c_j$ and total parity $\tau$, its image under $N$ is the array $\tau+r_i+c_j$. Every pair $(r,c)$ with $\sum r=\sum c$ occurs, by filling one row and one column to prescribe the marginals. Since $m$ is even, $(r,c)\mapsto(r+\tau\mathbf1,c)$ permutes these pairs. Hence the code is exactly
$$
        \mathcal V=\{(f_i+g_j)_{ij}:\ \sum_i f_i=\sum_j g_j\}.
$$
Simultaneously complementing $f,g$ is the unique nontrivial redundancy. Thus $\dim\mathcal V=2m-2$. If $a,b$ are the weights of $f,g$, its weight enumerator is
$$
 \frac12\sum_{\substack{0\le a,b\le m\\a\equiv b\pmod2}}
       \binom ma\binom mb\, z^{m(a+b)-2ab}.
$$
Choose the representative with $a+b\le m$. If $4\le s=a+b\le m$, the weight is at least $ms-s^2/2\ge4m-8$. For even $m\ge6$ this exceeds $2m$. The positive shells below it therefore come from $s=2$. At weight $2m-2$ there are exactly $m^2$ words, each the union of one row and one column with their intersection removed. At weight $2m$ there are $2\binom m2$ words, each the union of two rows or two columns.

At $m=56$ two coordinates in the same row or column occur together in 54 minimum words. Two in different rows and columns occur together in two. Indeed the minimum words are the open neighborhoods of the rook graph, and these are its two common-neighbor counts. Thus the code presented as a coordinate subspace, in any basis, recovers the rook adjacency. Each maximal clique is a full line: two distinct cells in one row have only that row's other cells as common rook neighbors, and the column case is identical. Among the 112 lines, disjointness partitions them into the two axes, up to exchange. Neither directions on graph edges nor a prior choice of row names enter the reconstruction.

## The local binary converse and the role of degrees

**PROVED.** For any $m\ge2$, take a simple undirected graph $X$ on an $m$-by-$m$ array. It is the residual graph of a Moore graph of degree $m+1$ with the specified root edge and axes if and only if

1. every pair in different rows and different columns has odd direct-plus-two-step route count, and
2. $\sum_v d(v)^2\le m^2(m-1)^2$.

In fact a positive route count in condition 1 suffices. The number of ordered off-diagonal routes of lengths one and two is $\sum_v(d(v)+d(v)(d(v)-1))=\sum_v d(v)^2$. Exactly $m^2(m-1)^2$ ordered cell pairs differ in both coordinates. The budget is therefore exhausted, with one route per such pair and zero for every pair sharing a line. Each neighborhood avoids its own row and column and meets every other line at most once, or two neighbors would have a midpoint on a forbidden pair. Thus every degree is at most $m-1$ and equality holds at every cell by the squared-degree identity.

Attach one head to each line, join all the row heads to $u$, all the column heads to $v$, and add $uv$. Every vertex has degree $m+1$. Within either set of heads, a pair has its unique route through its root. Heads from opposite sets have their unique route through their common cell. A cell lies on a head's line or has exactly one neighbor there. Among the cells, the line heads supply precisely the routes absent from $X$. Finally each root sees every cell through the corresponding head and each opposite head through the other root. Thus every distinct pair is adjacent or has one common neighbor, exclusively. The original grid gives the reverse implication.

For even $m$ the criterion can also be run without prespecified axes. Compute $N=X^2+X$ over $\mathbb F_2$. Require $J+N$ to be the adjacency of the $m$-by-$m$ rook graph, and check the degree moment. A genuine grid satisfies both, and the recovered lines give condition 1 of the converse. At $m\ge6$ the minimum-word construction above provides an independent way of finding those lines in a genuine candidate.

**A parity-preserving hostile.** Take any rectangle with four corners and indicator $s$. The binary involution $T=I+ss^{\mathsf T}$ is orthogonal. Its support has zero row and column parities, so $Ns=0$ and $TNT=N$. Hence $X'=TXT$ is symmetric with zero diagonal and $X'^2+X'=N$ exactly. For even $m\ge6$ it fails the converse. An exterior vertex sees at most two corners, because its neighbors occupy distinct lines. Two can only be opposite corners. If $e$ of the two rectangle diagonals are edges, the remaining $2-e$ opposite pairs have distinct exterior midpoints. Thus exactly
$$
        4(m-1)-2e-2(2-e)=4(m-2)
$$
exterior vertices see one corner. Conjugation toggles their four contacts, increasing each of their degrees by two. This gives 216 exterior degree violations at $m=56$ despite preserving every bit of route parity.

## Binary Jordan blocks

For even $m$, $N^2=0$ since $R^2=C^2=J^2=0$ and the three matrices commute. On an array $f_i+g_j$, the matrix $X$ sums all values of $f$ and $g$ outside the incident row and column. Thus $X$ fixes every array in $\mathcal V$, since $\sum f=\sum g$. From $(X+I)N=0$ it follows that the elementary divisors of $X$ divide $x(x+1)^2$. The number of size-two blocks at one is $\operatorname{rank}N=2m-2$.

For $m=56$ the [integral spectrum](../nested_moore_shells_edge_grid_20261126/README.md) is $55^1,(-1)^{110},7^{1617},(-8)^{1408}$. Its reduction gives 1,408 simple zero blocks, 1,508 simple one blocks, and 110 size-two one blocks.

**FINITE-EXACT controls.** Run `python3 -B grid_check.py` in this directory. The [replay](grid_check.py) checks all 15 rooted edges of Petersen and all 175 of Hoffman–Singleton. At $m=6$ it recovers every rook pair by the minimum-word counts 4 and 2, with 36 words of weight 10 and 30 of weight 12. Each grid has 16 simple zero blocks and 10 double one blocks. On one rooted grid it checks all 225 rectangle switches, each with unchanged binary route matrix and 16 exterior degree increases. At $m=2$ there are only two double one blocks and the four-corner switch covers the whole grid; the minimum-word recovery statement requires $m\ge6$.
