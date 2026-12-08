# Which prime cycles close into Platonic solids?

Fix an odd prime $p$. Two questions can be asked of the same finite quotient of the primitive Pythagorean tree. Can its sheets over a projective slope be recovered by successive binary choices? Can the cycle of neighboring slopes around a vertex be recovered from the slope alone? The first condition selects the Fermat primes. The second selects exactly $p=3,5$. At level $5$ the face incidence actually gives the Petersen graph. Level $17$ retains the binary choices and displays exactly how face incidence begins to depend on the sheet.

## From a branch word to a triangular surface

**CITED.** In the Berggren parametrization a primitive triple has spinor $(m,n)$ and sides $(m^2-n^2,2mn,m^2+n^2)$. Two of the three forward branches act on $t=m/n$ by $D(t)=t+2$ and $U(t)=2-1/t$. The third branch $B(t)=2+1/t$ reverses determinant sign. The rational tree records the branch word. The finite construction below uses its reductions and forgets the word. The repo's every-modulus obstruction explains why a single residue observation cannot recover even its branch character. [THM-4808, Berggren non-backtracking tree and branch character](../../../01-canon/theorems/THM-4808-berggren-tree-is-non-backtracking-branch-character-pole-frame-every-modulus-obstruction-cusp-pairing.md)

**PROVED.** Modulo $p$, put $S=D^{-1}U$, so $S(t)=-1/t$. The translation $T(t)=t+1$ is $D^{(p+1)/2}$. These matrices generate $G=\mathrm{PSL}_2(\mathbb F_p)$, since upper translations and their $S$-conjugates give elementary row operations. On the finite set, inverses are positive powers. Even just the two determinant-one forward branches reach every nonzero spinor up to sign from the root $(2,1)$, since a nonzero vector extends to a determinant-one basis. The orbit of the single translation $D$ on slopes is a $p$-cycle on the finite slopes and one fixed point at infinity. Choosing a full basis gives a dart of the following surface.

Let $X_p$ have vertices the nonzero vectors of $\mathbb F_p^2$ modulo simultaneous sign. Join $[v]$ and $[w]$ when $\det(v,w)=\pm1$. For a neighbor represented with $\det(v,w)=1$, put its neighbors around $[v]$ in the order

$$
[w], [w+v],\ldots,[w+(p-1)v].
$$

Changing the representative of $v$ changes the required representative of $w$ by the same sign and leaves the order intact. An edge has exactly two common neighbors, $[v+w]$ and $[v-w]$, as can be seen by taking determinants in the basis $(v,w)$. The displayed order gives the triangular faces between consecutive neighbors. Every ordered adjacent pair determines one determinant-one basis modulo simultaneous sign, so $G$ acts regularly on darts. This is the classical level-$p$ Farey map on the compact modular curve of full level $p$. Its graph covering of the complete graph is also classical. The arguments below give explicit matching, cyclic order, and factorization tests in the Pythagorean slope coordinates. [Singerman–Strudwick, *The Farey Maps Modulo N*](https://arxiv.org/abs/1803.08851) · [Stanier, *Farey Maps, Spectra and Integer Continued Fractions*, chapter 3](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf) · [Earlier repo cusp identification, §5](../collatz_integers_as_irrationality_measures_20261014.md)

## The graph-cover criterion for Fermat primes

There is an integral check before taking any quotient. On the branch $D:t\mapsto t+2$ from $(2,1)$ the parameters are $(2+2k,1)$. For $j\ge1$ put $m=2^{2^{j-1}}$. At depth $k=(m-2)/2$ the primitive triple is $(m^2-1,2m,m^2+1)$, with hypotenuse $F_j$. The depths begin $0,1,7,127,32767$. The level $F_0=3$ is the odd leg of the root. This ray contains the composite $F_5$ as well. The graph-cover condition below supplies a prime-level criterion that the bare hypotenuse lacks. [Earlier Fermat ray and simultaneous frames](../platonic_fermat_berggren_overlap_20261206/README.md)

**PROVED.** Project $[v]$ to its line $L$ on the projective line. This is a connected $m=(p-1)/2$ sheeted graph covering of $K_{p+1}$. It factors into a tower of connected double graph covers exactly when $p$ is a Fermat prime, allowing the empty tower for $p=3$.

To see the covering, choose $v_\infty=(1,0)$ and $v_t=(t,1)$ for each $t\in\mathbb F_p$. A sheet label over $L$ is $x\in H=\mathbb F_p^\times/\{\pm1\}$, representing $[xv_L]$. Two different lines $L,M$ have a perfect matching between their fibers. Its formula is

$$
x\longmapsto [\det(v_L,v_M)]^{-1}x^{-1}.
$$

Walking the base triangle $\infty,t,u,\infty$ therefore acts on the starting label by $x\mapsto[t-u]/x$. Every constant in $H$ occurs. Products of two such walks give every translation of $H$, and every walk acts by $x\mapsto c x^{\pm1}$. This gives the full permutation group induced by closed walks, including its degeneracies (trivial for $m=1$, order two for $m=2$).

For any subgroup $J\le H$ the matching descends to labels in $H/J$. The cyclic group $H$ of order $m$ therefore gives a canonical tower of double covers if $m$ is a power of two. Conversely the degree of any tower of double covers is a power of two. For an odd prime this is equivalent to $p=2^{2^j}+1$, since an odd factor in the exponent of $2^r+1$ would factor that integer. The same cyclic group $H$ acts as the Galois group on real cyclotomic coordinates of the regular $p$-gon. Thus the sheet degree and the degree of $2\cos(2\pi/p)$ agree for a structural reason. The five known Fermat primes are $3,5,17,257,65537$; neither argument bounds their number. The next Fermat number $F_5=641\cdot6700417$ is composite. [Repo construction by period splitting](../fermat_polygon_chord_energies_and_period_splits_20261127/README.md) · [Conrad, *Fermat numbers and their factors*](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)

## The face-incidence criterion for Platonic levels

**PROVED.** For every odd prime $p$, the following conditions are equivalent.

1. The triangular surface $X_p$ has genus zero.
2. The unoriented cycle of neighboring slopes around a vertex depends only on its slope.
3. The projection to $K_{p+1}$ can carry all the triangular face incidences as an unbranched covering of closed triangulated surfaces.
4. The projective group generated by the two Berggren branches preserves the midpoint partition of the edges of $K_{p+1}$ defined below.
5. $p=3$ or $p=5$.

**Genus.** The number of darts is $|G|=p(p^2-1)/2$. Dividing by $p,2,3$ gives the respective numbers of vertices, edges, and faces. The genus is consequently

$$
g(X_p)=1+\frac{(p^2-1)(p-6)}{24}.
$$

**Cycles.** Above $\infty$, choose the lift $v=(a,0)$. The neighbor over $t$ has determinant-one representative $w_t=(t/a,1/a)$. Since $\det(w_t,w_u)=(t-u)/a^2$, its projected link on the $p$ finite slopes is the Hamiltonian cycle of step $\pm a^2$. Two sheets $a,b$ induce the same unoriented cycle precisely when $(a/b)^2=\pm1$. The number of different cycles per slope is therefore $m/\gcd(m,2)$. Projective transitivity gives the same test at every slope. If $p\equiv3\pmod4$, these cycles partition all edges of $K_p$. If $p\equiv1\pmod4$, they partition the edges whose differences are squares, the Paley graph, and each cycle occurs at two sheets. A surface covering would preserve every link up to reversal. At $3$ the covering is the identity. At $5$ the two sheets are exchanged by scalar multiplication by $i$, $i^2=-1$. This involution preserves triangles and reverses link orders (at $iv$ the determinant-one representative of the image neighbor is $-iw$). It fixes no cell, because vertices in a simplex have distinct slopes. Its surface quotient has Euler characteristic one, the projective plane. This proves the sufficiency in condition 3. The same scalar quotient exists for every $p\equiv1\pmod4$, and the link test shows exactly which sheets can be identified over the slope set while keeping its incidences.

**Midpoints.** For $t\in\mathbb F_p$ let $M_t$ pair $\infty$ with $t$, and $t-j$ with $t+j$ for nonzero $j$ taken up to sign. These $p$ perfect matchings partition the edges because every finite edge has a unique midpoint. Translation permutes them, and $S(x)=-1/x$ preserves $M_0$. For $t\ne0$ the edge $(0,2t)$ shows that $S(M_t)$, if a member of the partition, must be $M_{-1/(2t)}$. The edge $(\infty,t)$ also maps correctly. For all remaining pairs $j\notin\{0,t,-t\}$, the image midpoint equals $-t/(t^2-j^2)$. Equality with $-1/(2t)$ requires $j^2=-t^2$ for every such $j$, forcing $p-3\le2$. At $3$ this requirement is empty. At $5$ the remaining values are $j=\pm2t$, and both satisfy it. Together $S,T$ generate $G$.

At $p=17$ the three successive double covers run from $K_{18}$ up to a surface of genus $133$, with $144$ vertices, $1224$ edges, and $816$ triangles. Over a slope the eight sheets give four distinct cycles of length $17$, each repeated twice. The midpoint action already fails on $t=1,j=2$. Thus the first larger constructible prime concretely separates the binary tower from the spherical criterion.

## The middle level and the Petersen graph

Full level $4$ supplies the missing dual pair. There are six primitive vectors modulo $4$ up to sign, with two above each of the three nonzero vectors modulo $2$. Two such vertices are adjacent exactly when their reductions differ, since the units modulo $4$ are precisely $\pm1$. Their graph is $K_{2,2,2}$, the octahedron, with cube dual. Here $D=T^2$ has order two, and yields no square root of $D$ inside its cyclic subgroup. Modulo $2$ even all three rational tree generators act by identity or inversion, while translation by one gives a different transposition. The unit translation is additional information at this level. The full regular maps at levels $3,4,5$ respectively have vertex/face counts $(4,4),(6,8),(12,20)$. Choosing vertices or dual vertices gives the five Platonic solids, and adding one to the resulting counts gives the historical Pollock budgets $5,7,9,13,21$. This selects the five named figurate-number problems; each additive bound has its own proof status. [Fisher, *The Cassels–Tate Pairing and the Platonic Solids*](https://www.dpmms.cam.ac.uk/~taf1000/papers/ctp.pdf) · [Platonic term counts and their corrected bounds](../platonic_fermat_torsion_budgets_20261201/README.md)

At level $5$ the sphere is the icosahedron, its dual the dodecahedron. The quotient has vertex graph $K_6$ and dual graph Petersen. There is an explicit five-element set intrinsic to this description. On the six slopes, each $K_6-M_t$ is an octahedral graph. The projective action permutes the five matchings and hence these five copies of the level-$4$ graph. [THM-4839, regular maps and the hemi-dodecahedral Petersen graph](../../../01-canon/theorems/THM-4839-unit-cayley-graphs-toroidal-maps-petersen-klein-four-belyi-pythagorean-frey.md)

**PROVED.** Color each slope edge by its matching $M_t$. For each of the ten triangular faces of the quotient, take the two colors missing from its three edges. This labels its dual graph by the two-element subsets of five colors, with adjacency precisely disjointness.

Indeed the union of any two of the matchings is an alternating six-cycle. A triangle missing both colors is one of the two complementary triples in its bipartition. Complementary triples cannot both be faces. To check this, $G$ is transitive on faces and the face $\{\infty,0,1\}$ has complement $\{2,3,4\}$. Above $2$, the images under $x\mapsto-1/(x-2)$ of the other two slopes are $4,2$, which differ by $2$ and hence fail the step-$\pm1$ link test at infinity. Thus ten faces have ten distinct missing pairs. Across the edge $\{\infty,0\}$ the two faces use third slopes $1,-1$, giving missing pairs $\{2,4\},\{1,3\}$. Edge transitivity gives disjointness for every adjacency. Each pair has just three disjoint partners, exactly the degree of the dual graph. This recovers $KG(5,2)$ from the modular incidence and exhibits the five labels on which it lives. [Repo six-point Petersen incidence](../moore_mazur_contacts_20261129/TORSION.md)
