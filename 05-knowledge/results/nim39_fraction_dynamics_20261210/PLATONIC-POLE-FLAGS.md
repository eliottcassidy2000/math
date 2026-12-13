# A ternary refinement of a spherical map selects the five Platonic poles

Start with the boundary of a tetrahedron. Given a triangulated sphere, make its old edges the new vertices. Join the midpoints of consecutive edges in each old triangle. This **medial map** has one triangular face per old triangle and one polygon per old vertex. Triangulate the latter polygons by diagonals, allowing every choice and adding no vertices. Repeat. At each stage ask whether the new triangulated sphere can be equivelar (all its vertex degrees equal). The unit of counting is an edge of the preceding map; the five vertex counts are outputs.

**PROVED.** Precisely stages $j=0,1,2$, starting at zero, admit an equivelar sphere. They give the tetrahedron, octahedron, and icosahedron. Both allowed diagonal systems at stage two give the icosahedron. Taking the polar maps adds the cube and dodecahedron and identifies the self-dual tetrahedron. The same three stages, among *all* stages, are exactly the ones where the peak of either pulled figurate polynomial is a power of two.

## The integer obstruction and its converse

For every triangulated sphere, Euler and $3F=2E$ give $E=3V-6$. Thus the new vertex count satisfies $V'-3=3(V-3)$ independent of all diagonal choices. The tetrahedral initial condition gives
$$
 V_j=3+3^j,\qquad E_j=3+3^{j+1},\qquad F_j=2+2\cdot3^j.
$$
An equivelar triangulation on $V_j$ vertices must have integer degree $6-12/V_j$. This gives $3,4,5$ at the first three stages and lies strictly between five and six at every later stage. In flag language the stabilizer orders at an edge midpoint, triangular face center and vertex are $(2,3,r)$. The positive spherical excess $1/2+1/3+1/r-1$ permits exactly $r=3,4,5$ for a nondegenerate triangular polyhedron. Ordering the vertex and face marks distinguishes the polar pair; the rotation group alone identifies each pair. [Spherical triangle groups, Klug, Musty, Schiavone and Voight, §3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B35C2AF62E6B546EE7F86F46E794A71A/S1461157014000084a.pdf)

The tetrahedral medial has only triangular faces and is the octahedron. The octahedral medial is the cuboctahedron, on the twelve permutations of $(\pm1,\pm1,0)$. In each of its six square faces choose a diagonal. On $x=\pm1$, choose the endpoints with $y=0$; on $y=\pm1$, choose $z=0$; on $z=\pm1$, choose $x=0$. Each vertex belongs to exactly one chosen diagonal, so every degree becomes five. The opposite cyclic choice works too. These are the only possibilities: on a vertex $(\epsilon,\delta,0)$ the indicators that its $x$-face and its $y$-face select it sum to one, independently for all four signs. The choice must therefore be constant on each pair of opposite faces. The analogous requirements for the other axes force one of the two cyclic choices. The result is the combinatorial icosahedron by the equivelar sphere classification. This operation gives the **face lattice**; the unchanged Euclidean midpoints and the added diagonals need not be an edge-length-regular realization.

Even if one starts with an arbitrary triangulated sphere, a regular triangular target determines its predecessor. The medial vertices already have degree four, excluding the tetrahedron as target. An octahedral target permits no diagonal, so all old vertices had degree three. For an icosahedral target the new diagonals are pairwise vertex-disjoint. A triangulation of a polygon with at least five corners necessarily has two diagonals sharing a vertex: its dual tree has at least two edges and hence a triangle incident to two diagonals. Thus every old vertex had degree at most four; Euler for the forced six-vertex source gives average exactly four. The predecessors therefore have the tetrahedral and octahedral face lattices respectively.

### Recovering the starting flag from the cubic Moore graph

Take the Petersen graph on the ten pairs of a five-set, adjacent for disjointness. Its maximum independent four-sets are the stars at the five labels. For a chosen star $S$, the six remaining vertices are the edges of the tetrahedron on the remaining four labels. Their induced Petersen graph is precisely the matching of three opposite edge pairs. Complementing on those six vertices recovers the octahedral graph. Each member $\{p,x\}$ of the removed star has as neighbors the three edges avoiding both $p$ and $x$. These are the three medial vertices of the tetrahedral face opposite $x$. Thus $(\mathrm{Petersen},S)$ recovers both the tetrahedral seed and the first medial with its original four triangular faces identified. Counting all choices of $S$ gives five copies related by symmetry. The five prime births provide explicit Petersen labels. [Cubic Moore selector and its stars](FERMAT-CLOCK.md)

The stabilizer of $S$ permutes the four tetrahedral labels as $S_4$. Realize them by the cube sign vectors with coordinate product $+1$. Their isometries are coordinate permutations and sign changes of product $+1$. The parity of the axis permutation is the parity on the four tetrahedral vertices. Thus even permutations preserve each of the two cuboctahedral diagonal systems, and odd permutations exchange them. The unordered refinements are intrinsic; a consistent orientation convention on the tetrahedral labels specifies one.

## Two pole lengths, and a binary test on the entire ternary sequence

The geometric punctured polygon lengths for a stage and its polar are
$$
 s_j=V_j-1=3^j+2,\qquad t_j=F_j-1=2\cdot3^j+1=2s_j-3 .
$$
The last identity holds for any triangulated sphere and its dual. These are cardinalities of punctured vertex sets. Realizing the cyclic ordering as a walk on the punctured boundary has the separate chord cost computed in the [shape-clock theorem](../prime_cycle_surfaces_20261207/SHAPE-CLOCK.md). As abstract graphs the resulting odd polygons are degree-two Moore cycles of diameters $(3^j+1)/2$ and $3^j$.

The same $t_j$ has an elliptic interpretation **at every stage**. On any real elliptic identity circle take the subgroup of order $3^{j+1}$, and orient differences by their least nonzero ternary digit. Its exact minimum odd-function pole at the identity is $2\cdot3^j+1$. If $t_j$ is prime then $t_j\equiv3\pmod4$, and on a subgroup of that order the quadratic-residue (Paley) orientation has minimum pole $(t_j+3)/2=s_j$. At the first three stages the ordered pole pairs are $(3,3),(5,7),(11,19)$. This two-step transfer uses different marked subgroups of the same real elliptic curve. [Ternary pole formula](ELLIPTIC-ODD-TOURNAMENTS.md) · [Paley pole formula](ELLIPTIC-MOORE-COVERS.md)

For a pulled three-polytope with $V$ vertices the peak is $\max(1,V-4)$, giving
$$
 d_j=\max(1,3^j-1),\qquad d_j^\vee=\max(1,2(3^j-1)).
$$
For $j>0$ both peaks are powers of two exactly at $j=1,2$. For odd $j>1$, $(3^j-1)/2$ is odd and exceeds one. For even $j=2k$, the factors $3^k-1$ and $3^k+1$ would be powers of two differing by two, forcing $2,4$ and $k=1$. Together with the initial constant peak one, this proves the equivalence with the spherical stopping rule. The selected peak degrees are $1,2,4,8,16$; their binary norm circles have prime orders $3,5,17,257,65537$. These match the actual first-return conditions on the marked Berggren address tree. On **every** later medial stage both norm-circle orders $2^d+1$ are composite, since both exponents have an odd divisor greater than one. This covers this ternary sequence of exponents and leaves the unrestricted Fermat-prime problem open. [Pulled peak invariant](../prime_cycle_surfaces_20261207/SHAPE-CLOCK.md) · [Sibling-return test](FERMAT-CLOCK.md)

The polygon primality test itself can pass again: $j=4$ has $s_j=83$ and $t_j=163$, both prime, so it has both pole readings and both prime Moore cycles. Its vertex count $84$ would require degree $41/7$. The putative regular solid fails at the curvature equation, before any choice of diagonals.

### The smallest alternative seed that restores a binary peak

**PROVED.** Let the initial triangular sphere have $V_0=3+h$ vertices, with any integer $h\ge1$. At depth $j\ge1$ its peak is $h3^j-1$ and its polar peak is twice that. The least possible seed surplus giving a power of two at this depth is exactly
$$
                  h_{\min}(j)=\frac{2^{3^{j-1}}+1}{3^j}.
$$
Indeed $h3^j-1=2^k$ requires $k$ odd and $v_3(2^k+1)=1+v_3(k)$. For an odd $u$ coprime to three, the binomial expansion of $(-1+3)^u$ gives $v_3(2^u+1)=1$. Each subsequent cubing adds one to the valuation since $x^2-x+1\equiv3\pmod9$ when $x\equiv-1\pmod3$. Hence $3^{j-1}\mid k$, and the smallest possible $k=3^{j-1}$ attains the bound. Every integer $h$ is realized by some triangulated sphere, by successively subdividing a triangular face with a new interior vertex. In particular each fixed seed has only finitely many successful depths: $3^{j-1}\le k<\log_2 h+j\log_2 3$ cannot hold for arbitrarily large $j$.

At depths one and two the minimum surplus is one. At the **first rejected Platonic depth** it jumps to $19$: $27\cdot19=513=2^9+1$. A 22-vertex seed attains peaks $512,1024$ after three refinements; no smaller triangulated seed can do so. The same factor gives $2^9=-1\bmod19$, and $2^3\ne-1\bmod19$, yielding exact order eighteen for doubling. This recovers the modulus of the signed Collatz-clock comparison from a geometric optimization over seeds. [The independently defined 19-clock](FERMAT-CLOCK.md)

## The first excluded sphere has 56 faces

At $j=3$ every triangulation of the medial icosahedron has $30$ vertices and $56$ triangles. Orienting each edge of the preceding icosahedron gives $60$ darts, and the general identity is $F'=2E-4=|\mathrm{darts}|-4$. Each old vertex now supplies a pentagon requiring two diagonals. Its order-five stabilizer cannot preserve any such pair: every pentagon diagonal has orbit five. Even an icosahedrally invariant choice of the refinement fails.

A tetrahedral mark gives the closest possible replacement for regularity. The coordinate group $A_4$ of cyclic axis permutations and sign changes of product $+1$ acts freely and transitively on the twelve icosahedral vertices $(0,\pm1,\pm\phi)$ and their cyclic permutations, where $\phi=(1+\sqrt5)/2$. A pentagon triangulation is a fan, specified by its common diagonal endpoint. Thus there are exactly five $A_4$-equivariant fan choices, determined by one of the five neighbors at $(0,1,\phi)$. If an old edge $uv$ meets the chosen fan apex at $u$, its new midpoint gains two diagonals there. At a neighbor of that apex in the pentagonal link it gains zero, and at either remaining position it gains one. Add the contributions from the two ends to its medial degree four. The resulting degree histograms, in order of the chosen neighboring coordinates, are

| Fan endpoint at the marked vertex | Multiplicities of the 30 new degrees |
|---|---|
| $(\pm\phi,0,1)$ | $4^6,6^{24}$ |
| $(\pm1,\phi,0)$ | $5^{12},6^{18}$ |
| $(0,-1,\phi)$ | $5^{24},8^6$ |

The two middle choices attain the minimum possible sum of squared degree deviations among **all** refinements, since their mean is $28/5$ and the two degrees are its adjacent integers. Their polars are 56-vertex fullerenes: cubic polyhedral graphs with twelve pentagons and eighteen hexagons. The twelve pentagons form four groups of three; within each group all three meet at one vertex, and no two groups contain touching pentagons. The checker constructs the 56 faces exactly using $\phi^2=\phi+1$ and tests these incidences. These two marked choices are interchanged by reflection in $x=0$.

The smallest prime field whose multiplicative clock contains elements of every local spherical order $2,3,4,5$ is $\mathbb F_{61}$, since $\operatorname{lcm}(2,3,4,5)=60$ and $61$ is prime. The folded Berggren branches at this prime have six collision sites $0,\infty,\pm1,\pm i$, leaving $62-6=56$ ordinary addresses. Thus both counts here equal $60-4$. The cyclic clock records local orders; the spherical rotations generally do not commute. The count supplies no face-address bijection, and the pentagon obstruction rules out an invariant choice of the refined faces under the original rotations. [61 and the six exceptional addresses](FERMAT-CLOCK.md)

## The Euclidean boundary is an elliptic isogeny

On a triangular **torus** the medial step gives $V'=3V$, and equivelar refinements can continue indefinitely. Start with a sufficiently large translation quotient of the triangular lattice. In every old-vertex hexagon use the central triangle on the same alternating three outgoing directions. The endpoints of an old edge use opposite directions, so its medial vertex is selected exactly once and gains exactly two diagonals. All degrees return to six.

More precisely, take $\omega=e^{2\pi i/3}$ and the unit triangular lattice $\Lambda=\mathbb Z[\omega]$. Develop the refined, simply connected plane triangulation with unit equilateral triangles. It is again the ordinary triangular tiling: there are six triangles at every vertex and the complete simply connected developed metric is flat. Old translations still act as translations, since an infinite-order orientation-preserving symmetry of the triangular tiling is a translation. Their lattice $L$ has index three in the new $\Lambda$, since there are three old undirected edge directions per old translation cell. The construction preserves rotation through $120^\circ$, so $\omega L=L$. On the order-three group $\Lambda/L$, multiplication by $\omega$ has order dividing three, and its automorphism group has order two. Thus $(1-\omega)\Lambda\subseteq L$. Both have index three, forcing equality.

The lattice covering $\mathbb C/L\to\mathbb C/\Lambda$ therefore realizes the degree-three endomorphism $[1-\omega]$ of the complex equianharmonic elliptic curve after scaling the source. The same holds on a large multiple of both lattices; in unit-edge coordinates the period length scales by $\sqrt3$ at every step, so subsequent maps remain simple triangulations. Two consistent identifications give $[1-\omega]^2=[-3\omega]$, ordinary tripling followed by a unit automorphism. Ordinary tripling on the **real** identity circle has three inverse points over each point, supplying the ternary tree used for the pole construction. The intermediate degree-three complex multiplication uses the complex curve. This gives a curvature-zero continuation of the spherical flag process, with an actual elliptic map explaining the ternary multiplier. [Real tripling and its pole cost](ELLIPTIC-ODD-TOURNAMENTS.md)

The same threshold appears on a concrete two-variable Weierstrass model. For an integer $r\ge3$ take $y^2=x^3+t^r$ over the punctured complex $t$-line. On this family the weighted scaling $(t,x,y)\mapsto(\lambda^6t,\lambda^{2r}x,\lambda^{3r}y)$ acts on the residue two-form $dt\wedge dx/(2y)$ by $\lambda^{6-r}$. Its exponent is positive for the three admissible spherical valences and zero at the flat torus. More precisely the spherical flag excess is $(6-r)/(6r)$, so both tests measure the same numerator. At $r=6$ substituting $(x,y)=(t^2X,t^3Y)$ trivializes the family over the punctured line as $Y^2=X^3+1$, the equianharmonic model above. In this Weierstrass family the discriminant is $-432t^{2r}$ and all smooth fibers have $j=0$; the form weight measures variation in the chosen model that the two fiber coefficients up to complex isomorphism lose.

**FINITE-EXACT replay.** Run `python3 -B platonic_pole_flags.py` in this directory to enumerate the 64 cuboctahedral square-diagonal choices, check a periodic medial torus, recover the five primes, and verify the first returning post-Platonic prime-pole pair. [Verifier](platonic_pole_flags.py)
