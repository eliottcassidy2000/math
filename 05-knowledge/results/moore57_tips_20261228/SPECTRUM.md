# An exterior spectral test for the restricted star

**PROVED.** Take the 53-branch exterior with 56 leaves per branch, reciprocal matchings, and girth at least five. Write $L$ for the exterior leaf adjacency and $M$ for the missing graph. All neighborhoods below are in $M$. Assume the first [local condition](../moore57_lines_20261228/STARS.md), namely $\lambda(x,y)\le57$ on edges. Set
$$
 R=4I+M=56I+J-I_{53}\otimes J_{56}-L^2-L,\qquad
 E=\bigoplus_{\rho\ge43}\ker_{\mathbb R}(R-\rho I).
$$
Fix **one arbitrary branch** $A$. The following are equivalent.

1. No induced five-tip star has three or more tips on one branch.
2. At each of the $56\cdot208=11648$ edges $xy$ with $x\in A$, there is a nonzero vector in $E$ supported inside $W_{xy}=N[x]\cap N[y]$.
3. This exterior admits a Moore completion.

In item 2 there is no sign condition, no assumed rank or positivity of $R$ and no compatibility test between the chosen vectors. Each vector will have to be a scalar multiple of the indicator of the entire line. In particular, failure at a single edge forces a restricted star. By the seven-branch version of the local condition, **at least 47 branches** must then contain star centers. The argument does not locate a star at that particular edge.

On contrasts of the retained branches, $E$ selects just the real $L$ eigenvalues satisfying $\theta^2+\theta\le13$. Thus it can be defined before one knows if the remaining eigenvalues are $7,-8$. The eigenvalue 212 at the overall constant is included.

## Necessity and the minimum support

Items 1 and 3 are the [previous equivalence](../moore57_lines_20261228/STARS.md). Given a completion with lines of incidence $N$ and internal cubic adjacency $D$, $R=NN^t$. On contrasts of the four erased branches $N^tN=56I-D-D^2\ge44I$. The branch constants map to the overall constants. Thus $\operatorname{rank}R=221$, $E=\operatorname{im}N$ and the line through $x,y$ supplies item 2.

For the converse consider any exterior satisfying item 2. A vector in $E$ has equal sums in all branches, since the branch constants of total zero lie in $\ker R$. A nonzero vector $w\in E$ of total sum zero has support of size at least 80. Indeed if $p,q$ count positive and negative coordinates and $a$ is their common absolute mass, then
$$
 39\|w\|^2\le w^tMw\le 2a^2-\|w\|^2,\qquad
 \|w\|^2\ge a^2(1/p+1/q).
$$
This requires $40\le2pq/(p+q)\le(p+q)/2$. Every $W_{xy}$ has size at most 59. Therefore every witness can be normalized to sum one on every branch, and this normalization is unique by taking differences. Call it $v_y$ for fixed $x$. It equals one at $x$ and at $y$, the only available positions in those branches.

## A possible inconsistency has too little energy

Fix one of these vectors $v$. Let $T$ be its support and
$$
 P=\{x\}\cup\{y\in N(x): v_y=v\},\quad p=|P|.
$$
Every member of $P$ has value one and meets all other points of $T$ by adjacency. Suppose $z\in T\setminus P$. Its witness $v_z$ differs from $v$, so the difference has support at least 80. Put $k=|T\cap W_{xz}|$. The whole of $P$ lies in this intersection. There are at most six branches with more than one point in $W_{xz}$ because it meets all 53 branches and has size at most 59. At least $p-6$ members of $P$ therefore cancel in $v-v_z$. Hence
$$
          80\le |T|+|W_{xz}|-k-(p-6)\le124-k-p.
$$
Since $k\ge p+1$, one has $2\le p\le21$. Within $T\setminus P$ the degree of $z$ is at most $k-p-1\le43-2p$. This holds at every such $z$.

Write $u=v|_{T\setminus P}$. It has sum $53-p$ and squared norm at least $50-p$. In fact every remaining branch contributes at least $1/b$ for $b$ occupied slots. Each of at most six extra slots reduces the bound by at most $1/2$. Retaining the $P$ to $T\setminus P$ cross term exactly and bounding the remaining adjacency form by maximum degree yields
$$
 \begin{aligned}
 v^t(M-39I)v
 &\le p(p-1)+2p(53-p)-39p+(4-2p)\|u\|^2\\
 &\le p(66-p)-(2p-4)(50-p)\\
 &=(p-19)^2-161\le128.
 \end{aligned}
$$
But on $E$ the matrix $M-39I$ is positive semidefinite, with constant eigenvalue 169. Thus the same form is at least $169\cdot53^2/2968>159$, a contradiction.

Consequently $T=P$, and the witness is a clique indicator with one point in each branch. Its members other than $x$ are precisely the neighbors choosing it. This produces four lines at every $x\in A$. If two distinct lines shared an edge, the upper bound on $\lambda$ would force at least $104-57=47$ common points. Their indicator difference would have support at most 12, impossible. The 224 lines use all edges by counting, and [uncolored recovery](../moore57_lines_20261228/COLOR.md) completes the graph.

The proof also works with the threshold 44. With one fixed anchor branch, the bound $\lambda\le57$ is only used at edges incident to that branch until the last paragraph. Elsewhere $\lambda\le90$ is enough, forcing intersection at least 14 and difference support at most 78.

## An exact version using the two roots and integer ranks

On the retained contrasts put $U=54L+62I$ modulo 71, as in [the changing coordinate](../moore57_exact_20261227/ROOTS.md). Then
$$
                 (U-14I)(U-56I)=-5R\pmod{71}.
$$
The image test concerns the part that survives this quadratic. At a genuine completion this part contains the readings of the [local exchanges](../moore57_lines_20261228/E7.md). The rank over the residue field alone can lose directions. Here is a finite lifting version without computing a real eigenbasis.

* Check $R\succeq0$, $R^2-43R\succeq0$ and $\operatorname{rank}_{\mathbb Q}R=221$. These are necessary. They imply $E=\operatorname{im}R$.
* For each tested edge, retain rows and columns outside $W_{xy}$. Require the resulting principal submatrix to have rank below 221. For a positive semidefinite $R=BB^t$ with $B$ of full column rank, this is exactly failure of injectivity of $B$ on the retained rows, giving item 2.
* In the last step one can equivalently require every order-221 principal minor there to vanish modulo $71^{72}$. Such determinants are nonnegative integers at most $4^{221}<71^{72}$ by the Gram bound. This is a divisibility statement about minors. Ordinary rational elimination is less expensive. The matrix to lift is the actual integer $R$, since the coordinate identity was only asserted at the first residue level.

These are additional equivalent tests under $\lambda\le57$. The test does not show that every exterior fails.
