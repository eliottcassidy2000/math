# The skew-spectrum cubic detects cuts and reconstructs every singular fiber

Fix a tournament on $n\ge6$ vertices, with $S_{ij}=1$ when $i\to j$, $S_{ij}=-1$ when $j\to i$, and $S_{ii}=0$. Switching a set means reversing all games across its boundary, i.e. conjugating $S$ by a diagonal sign matrix. This preserves the spectrum and can change the strong components. The [score cubic and component topologies](TOURNAMENT-TOPOLOGY.md) retain ordinary vertex degrees. The cubic here uses squared skew frequencies, which are invariant under switching. The [tetrahedral Pfaffian](../littlewood_tournament_tetrahedral_pfaffian_elliptic_halving_20261211.md) reads the four-vertex contribution. Six-vertex Pfaffians supply a second coordinate.

## Two coefficients and a rigidity theorem

**PROVED.** Put $d=\lfloor n/2\rfloor$, $C=\binom n2$, $\mu=C/d$. Write $\det(tI-S)=t^{n-2d}h(t^2)$, where $h(z)=\prod_{j=1}^d(z+w_j)$, $w_j\ge0$. The skew eigenvalues in pairs are $\pm i\sqrt{w_j}$. The first three elementary symmetric functions of the $w_j$ are $C,U,V$, where $U,V$ are respectively the sums of all principal determinants of orders four and six. In particular $U=\binom n4+8D$ for the number $D$ of induced diamonds, i.e. cyclic triangles with a common source or sink. Each four-vertex determinant is the square of its Pfaffian and equals 9 on a diamond and 1 otherwise. [Belkouche, Boussaïri, Lakhlifi and Zaidi, *Matricial characterization of tournaments with maximum number of diamonds*](https://arxiv.org/abs/1906.04672)

Take the monic normalization $6h^{(d-3)}/d!$ and substitute $z=x-\mu$. The result is $x^3+px+q$, with
$$
p=\frac{6U}{d(d-1)}-\frac{3C^2}{d^2},\qquad
q=\frac{6V}{d(d-1)(d-2)}-\frac{6CU}{d^2(d-1)}+\frac{2C^3}{d^3}.
$$
Indeed the uncentered cubic coefficients are $3\mu,6U/[d(d-1)],6V/[d(d-1)(d-2)]$. Equivalently, $p=-3\sum_j(w_j-\mu)^2/[d(d-1)]$ and $q=2\sum_j(w_j-\mu)^3/[d(d-1)(d-2)]$. The Weierstrass curve $y^2=x^3+px+q$ has three real branch abscissas counted with multiplicity by Rolle, so $-4p^3-27q^2\ge0$. At $n=6,7$ this coordinate pair recovers the entire spectrum, including its forced zero at odd order. At larger orders the construction retains the first three moments.

**Every singular fiber recovers the entire spectrum, at every order.** The cusp $(p,q)=(0,0)$ is equivalent to $w_j=\mu$ for all $j$. A noncuspidal singularity occurs exactly when $d-1$ of the $w_j$ coincide and the last differs. For a real-rooted polynomial, between successive distinct roots the derivative has a unique simple root, as follows from the strictly decreasing logarithmic derivative. At a root of multiplicity $k$, differentiation leaves multiplicity $k-1$. Iterating back from a double root of the cubic forces multiplicity $d-1$ in $h$. In that case put $\delta=(w_{\rm exceptional}-w_{\rm repeated})/d$. Then
$$
p=-3\delta^2,\quad q=2\delta^3,\quad \delta=-\frac{3q}{2p},\qquad
\{w_j\}=\{(\mu-\delta)^{[d-1]},\ \mu+(d-1)\delta\}.
$$
The superscript in brackets denotes multiplicity. This theorem describes the realized fibers without assuming all points of the discriminant are attained by tournaments.

## Sharp lower coordinate in each component topology

**PROVED.** Fix any realizable ordered list of strong component sizes $b_1,\ldots,b_k$ (each size is 1 or at least 3). The least possible $p$ is
$$
\frac{6}{d(d-1)}\left[\binom n4+8\sum_{i:b_i\ge3}(n-b_i)(b_i-2)\right]-3\mu^2.
$$
Every cyclic triangle belongs to one strong component $B$. Every external vertex completes it to a diamond, because all games between two strong components point in one direction. Hence $D(T)=\sum_B[D(B)+(n-|B|)c_3(B)]$, where $c_3$ counts cyclic triples. The [sharp strong-component triangle minimum](TOURNAMENT-TOPOLOGY.md) gives $c_3(B)\ge |B|-2$ for $|B|\ge3$. Inside each nonsingleton block reverse the outer edge of a transitive ordering. Its $b-2$ cyclic triples share both endpoints. Every other vertex beats the last endpoint and loses to the first, so no vertex completes one of these triangles to an internal diamond. This realizes the bound in every block order. Equality requires all internal diamond counts to vanish, and each nonsingleton proper block to attain its triangle minimum. For one strong block the internal diamond condition alone suffices.

**PROVED.** Any nonempty directed cut $A\to B$ of sizes $a,b$ forces
$$
p\le -\frac{3}{(d-1)^2}\max(0,ab-\mu)^2.
$$
Testing $S$ against the two normalized side indicators gives $\|S\|\ge\sqrt{ab}$ and $\max w_j\ge ab$. If $M=\max_j(w_j-\mu)$ then $\sum_j(w_j-\mu)^2\ge dM^2/(d-1)$ by Cauchy–Schwarz on the other $d-1$ entries. The same bound applies to disjoint uniformly directed subsets even if they do not exhaust the tournament. When $ab>\mu$, equality requires $\max w_j=ab$ and every other frequency squared equal. The node theorem then recovers all of them.

## Exactly which topologies occur at the cusp

**PROVED, conditional on a cusp tournament existing at the given order.** For even $n$, $p=0$ is exactly $S^2=-(n-1)I$, the skew-conference equation. For odd $n$ it is exactly $S^2=-nI+vv^t$ for a sign vector $v$. Indeed $S^2$ is symmetric, with one-dimensional nullspace in the odd equality case, and diagonal entries $-(n-1)$ force the entries of its norm-$\sqrt n$ nullvector to have absolute value one. Switching by $\operatorname{diag}(v)$ makes the nullvector constant and the oriented tournament regular.

A directed cut at the cusp has $ab\le\mu\le n$. With both sides of size at least two it would have $ab\ge2(n-2)>n$. A nonstrong tournament therefore has a universal source or sink. Both together would give $(S^2)_{\rm source,sink}=n-2$, whereas a cusp allows off-diagonal absolute value at most one. With a universal vertex deleted the remainder must be strong, since any further component boundary would give either a cut with both sides of size at least two or the forbidden opposite universal vertex. The component-partition topology thus has either two or four open sets. The forward reachability topology has respectively two or three.

There are exactly $2n$ nonstrong labeled representatives in **every** cusp switching class of $2^{n-1}$ representatives. For each vertex its requested row signs uniquely prescribe the switch modulo overall sign, so each choice of a universal vertex and its source/sink orientation occurs exactly once. The previous paragraph ensures these $2n$ choices are distinct.

## What survives vertex deletion

**PROVED.** Denote principal characteristic polynomials by $\chi_I(t)=\det(tI-S[I])$. At an even cusp, every marked subset $I$ obeys
$$
\chi_{I^c}(t)=(t^2+n-1)^{d-|I|}\chi_I(t).
$$
Jacobi's complementary minor identity reads the complement using the principal resolvent on $I$. Here $(tI-S)^{-1}=(tI+S)/(t^2+n-1)$, and $\det(tI+S[I])=\chi_I(t)$ by transposition. At an odd cusp, border $S$ by the column $v$, row $-v^t$ and a zero diagonal entry at $\infty$. The resulting even matrix $\widetilde S$ squares to $-nI$ since $Sv=0$. The even result yields
$$
\chi_{I^c}(t)=(t^2+n)^{d-|I|}\widetilde\chi_{I\cup\{\infty\}}(t).
$$
Both are identities of rational functions with polynomial left sides, including when the exponent is negative. In even order deletions of up to three vertices have spectra determined by size. Four deleted vertices expose their diamond bit. In odd order the first possible distinction is at three deleted vertices. In the regular gauge $v=\mathbf1$, $\infty$ is a sink, so the distinguishing bit is exactly whether the three deleted vertices form a cycle. This shares a resolvent mechanism with the repository's [edge-rooted Moore grid calculation](../littlewood_moore_grid_cubic_spectral_compression_20261212.md), which uses its own grid relation.

If a universal source is deleted from an even cusp, its remainder $R$ satisfies $R\mathbf1=0$, $R^2=-(n-1)I+J$ by taking blocks of $S^2$. It is a doubly regular tournament: on $m=n-1$ vertices, equal outdegrees and the off-diagonal products of rows of $R$ give $(m-3)/4$ common out-neighbors per pair. Deleting a universal source from an odd cusp gives $R\mathbf1=-w$ with balanced sign vector $w$, by choosing the kernel sign $v=(1,w)$. Its squared frequencies are $1$ once and $n$ with multiplicity $d-1$ by the one-deletion identity. A universal sink gives the reversed statement. Thus the odd cusp runs directly into a fully recoverable nodal spectrum after one deletion (when the remaining order is at least six).

## The negative node is exactly a punctured conference tournament

**PROVED.** For every $n\ge6$, the only noncuspidal singular pair with $q<0$ is $(-12,-16)$, if it occurs. At even $n$ it occurs precisely as a deletion of **two** vertices of an even skew-conference tournament. At odd $n$ it occurs precisely as a deletion of **three** such vertices. Conversely, every deletion of the specified size from a skew-conference tournament of the corresponding order realizes this pair. Each resulting fixed labeled tournament has a unique conference completion up to switching and permuting the new vertices. The numbers of labeled completions with the original games fixed are $2^2 2!=8$ and $2^3 3!=48$, respectively.

The prescribed spectral extensions in the corresponding residue classes are classical results of Greaves and Suda. The even-order eight-completion statement is also proved in the repository's negative coherent Gram analysis. Here the singular Weierstrass fiber selects both parities without a residue assumption, and the four tetrahedral lines give the odd-order count. [Greaves–Suda, Theorems 4.1–4.2 and §4.1](https://arxiv.org/abs/1601.02769) · [Riemann's two-vertex inverse and general border criterion](../riemann_tournament_even_gram_border_inverse_and_skew_spectrum_20261212.md)

For integrality, the repeated and exceptional values $w_0,w_1$ are rational because the two multiplicities in $h$ differ and Galois conjugation preserves multiplicity. They are algebraic integers, hence integers. Modulo two $S=J-I$, so $\det(tI-S)=t^{n-2d}(t+1)^{2d}$ over $\mathbb F_2$. This forces both $w$ values odd and positive. In both parities $\mu$ is odd. Thus $\delta=\mu-w_0$ is even, and $w_1=\mu+(d-1)\delta>0$ rules out $\delta\le-4$ for $d\ge3$. At negative $q$ the sole possibility $\delta=-2$ gives the claimed pair. The conference deletion formula above proves the forward construction, since the characteristic polynomials of any two- or three-vertex skew sign matrices are $t^2+1$ and $t(t^2+3)$, respectively.

**Completion at even order.** The negative node gives $w_0=n+1$, $w_1=1$. Then $G=S^2+(n+1)I$ is positive semidefinite of rank two, with both nonzero eigenvalues $n$, diagonal 2, and off-diagonal entries even. By Cauchy its entries lie in $\{0,\pm2\}$ off the diagonal. Its Gram vectors lie on two perpendicular axes. Thus $G=2uu^t+2ww^t$ for two signed indicators of disjoint supports covering the vertices. Their supports both have size $n/2$ by the eigenvalues. On their plane $S$ squares to $-I$, so $Su=\pm w$ and $Sw=\mp u$. Border $S$ by the sign column $x=u+w$, its negative transpose, and zero. Its square has top left block $-(n+1)I+(u-w)(u-w)^t$ and last off-diagonal column $Sx=\pm(u-w)$. This is the odd cusp equation. All four choices $x=\pm u\pm w$ work. Conversely an odd cusp extension forces $G=xx^t+zz^t$ by taking its leading square block, hence $x$ belongs to this plane, whose only sign vectors are those four. The odd cusp has two conference extensions, the two signs of its kernel vector. This yields eight ordered completions. Switching or permuting the two new vertices acts freely on these eight, since the two border columns span the plane. It follows that all are equivalent under these operations.

**Completion at odd order.** Now $w_0=n+2$, $w_1=3$. The positive semidefinite matrix $G=S^2+(n+2)I$ has rank three, eigenvalues $n+2,n-1,n-1$ on its image, diagonal 3, and odd off-diagonal entries. Two of its Gram vectors are either parallel or have inner product $\pm1$. Let $c_i$ be the multiplicities of the unoriented Gram lines. Computing $\operatorname{tr}(G^2)$ from its entries and from its eigenvalues gives
$$
n^2+8\sum_i c_i^2=(n+2)^2+2(n-1)^2,\qquad \sum_i c_i^2=(n^2+3)/4.
$$
Three or fewer lines would force $\sum c_i^2\ge n^2/3$, impossible. Take one representative on each of the $l$ lines. The rank-three Gram bound $(3l)^2\le3(l^2+8l)$ gives $l\le4$. At $l=4$ equality holds, and the representative Gram matrix has three eigenvalues 4 and one zero. Its diagonal forces the matrix to be $4I-ss^t$ for a sign vector $s$. After changing representative signs this is the Gram matrix of $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$. Therefore $G=BB^t$ for an $n\times3$ sign matrix. All four cube diagonals occur as its row lines.

Write $M=B^tB=(n-1)I+vv^t$, where $v$ is a three-entry sign vector by the spectrum and diagonal. Since $SG=GS$, the image of $B$ is invariant. Write $SB=-BK$ for its unique induced matrix $K$. Commutation with $G$ implies $KM=MK$, and skew symmetry of $S$ gives $MK=-K^tM$, so $K$ is skew. From $S^2B=B(M-(n+2)I)$ we get $K^2=-3I+vv^t$. A real skew matrix on three coordinates acts by cross product with a vector, whose square is its outer product minus its squared norm times the identity. Here that vector must be $\pm v$. Thus $K$ itself has tournament signs. The bordered matrix with blocks $S,B;-B^t,K$ squares to $-(n+2)I$, giving the desired conference extension.

Every possible border is such a sign factorization of $G$, and $K$ is forced. All factorizations differ by an orthogonal map preserving the four cube diagonals. This group consists exactly of the 48 signed coordinate permutations. Indeed there are at most $4!$ line permutations and the kernel consists of $\pm I$, since the lines span and have nonzero pairwise inner products. All 48 signed coordinate permutations work and act freely since $B$ has rank three. This proves the count and uniqueness. In particular, existence at a negative node reduces to skew-conference existence at a specified larger order. The tetrahedron in the odd-order proof is the Gram geometry forced by the discriminant, with its four line multiplicities still visible in $S$.

## A smooth fiber can hide opposite topological endpoints

**PROVED.** Start with a transitive order on $n\ge6$ and switch any interior vertex $v$. The remaining vertices are still transitively ordered, and there is a Hamilton cycle from $v$ through them in increasing order back to $v$. The original tournament has $n$ strong components and the switched one has one. They have exactly the same skew spectrum. At $n=6$, the transitive tournament has $C=15,U=15,V=1$ (the six-vertex Pfaffian is 1 by expansion in the first row). Both have $(p,q)=(-60,176)$ and $-4p^3-27q^2=27648>0$. This example identifies precisely the orientation information that the score and skew readings treat differently. Statements above count components, diamonds or spectral frequencies. No extremal Hamilton-count claim is involved.

**FINITE-EXACT.** Run `python3 skew_topology_cubic.py` from this folder for all $2^{15}$ labeled six-tournaments and the complete labeled switching classes of the order-seven Paley example and its order-eight conference extension. There are six distinct spectra at order six. The nodal fibers $(-12,-16)$ and $(-12,16)$ have 3,840 and 1,280 labeled representatives. The checker also tests all marked deletions of the two cusp examples and reconstructs the 48 conference completions of an order-nine negative-node example.
