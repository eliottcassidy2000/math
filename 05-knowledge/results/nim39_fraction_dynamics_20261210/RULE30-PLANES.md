# Rule 30 reads losing planes by coloring a graph

The outcome of four-coin Nim with distinct heaps depends on the XOR of the addresses. For a binary update $F$ consider an input plane $x,x+u,x+v,x+u+v$, with addition over $\mathbb F_2$. Its output has zero XOR exactly when the mixed second difference vanishes. For a quadratic rule this test can be independent of $x$. That observation gives an exact count on cycles, complete graphs and bipartite graphs, together with an important collision correction when the update can identify coins. [Four-coin criterion](FOUR-COINS.md) · [Other Rule 30 work on the periodic board](../nim_8x8_tartan_tournament_and_fractran_20261211.md)

**PROVED.** Let a graph $G$ index a family of output coordinates $x_i x_j$ for its edges $ij$, allowing arbitrary affine functions added to each output. Attach to each vertex the column $(u_i,v_i)$, one of $0,A,B,C\in\mathbb F_2^2$. The four outputs have zero XOR iff every connected component of the subgraph induced by the nonzero columns has a single color. Thus for uniform independent $u,v$ the probability is
$$
 4^{-|V(G)|}\sum_{S\subseteq V(G)}3^{c(G[S])},\qquad c(\varnothing)=0.
$$
Indeed the output at an edge has mixed difference $u_i v_j+u_j v_i$. Two binary two-vectors have nonzero determinant precisely when they are nonzero and different. This proves the formula site by site. To require independent input directions, subtract the three choices of one global nonzero color for each nonempty $S$ and exclude the empty support. Retaining the original input as additional output coordinates makes this an injective map of addresses. Equivalently implement the products by reversible gates $(x,b)\mapsto(x,b+(x_ix_j)_{ij})$.

On the shape axis $K_5$, retaining all pair products destroys every nondegenerate losing plane. On the rectangular axis $K_{3,3}$, retaining the nine cross products preserves exactly the planes whose two directions vary entirely on a single shore. If both shores vary, the nonzero induced subgraph is connected. If only one shore varies, its vertices have no edges. Each shore has seven two-dimensional direction subspaces; the full six-dimensional space has sixteen cosets per such subspace. Exactly $224$ of its $10,416$ planes survive in the injective readout. The same argument classifies all complete multipartite graphs. [Related rotation games on the actual flow spaces](MONODROMY.md)

## Cycles and delayed interactions

Take a cyclic row of $h$ bits with ordinary Rule 30, $R(x)_i=x_{i-1}+(x_i\vee x_{i+1})$. Its only quadratic term is $x_i x_{i+1}$, so the graph above is the cycle. Its compatibility matrix on the four columns allows all transitions involving 0 and permits a nonzero color to follow itself. The two-dimensional space of contrasts between nonzero colors has eigenvalue 1. On the remaining space the eigenvalues are $1\pm\sqrt3$. Hence for uniform $x,u,v$,
$$
 \Pr\big(D_uD_vR(x)=0\big)=
 4^{-h}\big((1+\sqrt3)^h+(1-\sqrt3)^h+2\big).
$$
More generally a single translated product with lag $a$ on the row replaces the single cycle by $\gcd(h,a)$ cycles of length $h/\gcd(h,a)$; multiply their coloring counts. For the triangular open-boundary rule $F_i=x_i+(x_{i-1}\vee x_{i-2})$ with missing bits fixed to zero, $F$ is a dyadic permutation, and only the first $h-1$ direction columns constrain one another. Its raw probability is $A_{h-1}/4^{h-1}$, where $A_0=1,A_1=4,A_{m+2}=2A_{m+1}+2A_m$ count compatible words on paths. For both rules the exponential rate of the raw probability is $(1+\sqrt3)/4$.

**Distinct output coins matter on a cycle.** For $n=2^h$ write $E$ for the raw number of successful ordered triples $x,u,v$. Put $m_{d,y}=\#\{x:R(x)=R(x+d)=y\}$, $C=\sum_d(\sum_y m_{d,y})^2$, $B=\sum_{d,y}m_{d,y}^2$. The number of unordered input planes that go to four distinct coins of zero XOR is
$$
            (E-3C+2B)/24 .
$$
Within a successful quadruple the events that the first output equals any one of the other three have counts $C$ each, and each pairwise or triple intersection means all four outputs agree, with count $B$. Four distinct outputs imply independent inputs, and each plane has 24 descriptions. Rule 30 has at most four cyclic preimages for each output: choose two successive input bits, then solve for the left bit successively from the output, rejecting inconsistent wraparound. Thus $C\le 4n^2$ since the ordered pairs $(x,x+d)$ with equal images number at most $4n$ and each has at most $n$ choices of the other basepoint. Removing collisions cannot change the asymptotic exponential rate since $2^{-h}=o(((1+\sqrt3)/4)^h)$.

**FINITE-EXACT.** At width three, $n=8$, no one of the fourteen planes maps to four distinct coins of zero XOR. At width eight the local tuple $(n,E,C,B)$ is $(256,795136,65764,454)$; exactly $24,948$ of $690,880$ input planes survive. On an $8\times8$ board updated row by row with cyclic Rule 30, the three conditions counted by $E,C,B$ factor independently over rows. Its exact distinct-plane survival fraction is
$$
 \frac{795136^8-3\cdot65764^8+2\cdot454^8}
 {256^8(256^8-1)(256^8-2)}
 \ \approx\ 2.54549450173\cdot10^{-11}.
$$
The board here is an individual 64-bit address, and four different such boards are the game position. Ordinary chess-line scans of a population ask a separate question. [Line scans and hidden torsion](GAMES.md)

Run `python3 rule30_planes.py` for direct cyclic updates and derivative counts at widths 3 and 8.

The graph rule also specifies what a cover preserves. For any surjective graph cover, lift a board by giving all vertices in each fibre the same bit. Every edge downstairs has an edge above it, so its quadratic parity vanishes upstairs iff it vanishes downstairs. On the dodecahedron–Petersen cover the graph-product test therefore preserves exactly the losing-plane predicate on fibre-constant lifts. The physical one-hole geography game on the same cover reverses the winner because a single forbidden vertex lifts to both of its preimages. [Geography and the antipodal fibre](GEOGRAPHY.md)
