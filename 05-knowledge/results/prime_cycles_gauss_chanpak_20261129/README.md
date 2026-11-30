# Prime cycles, Farey fractions and the Chan–Pak image

A four-vertex tournament encodes the Gauss disk and an arithmetic RH criterion in its primitive directed closed walks. The two vertex visit counts are essential. The ordinary length zeta already agrees on two tournaments with 13 and 17 Hamiltonian paths. For the image of the Hamiltonian-path count across **all** tournaments, there is a different criterion. A single missing value has a positive limiting density in a disk when lattice points are classified by their coordinate gcd. A smoothed version detects both image coverage and arithmetic RH in one estimate. [Disk and Mellin proofs](CIRCLE.md)

**OPEN.** Let $H(T)$ count directed Hamiltonian paths in a finite nonempty tournament and let $\mathcal H=\{H(T)\}$. Chan and Pak's Conjecture 6.2, credited to bof and Gordon Royle, asks whether $\mathcal H=\{1,3,5,\ldots\}\setminus\{7,21\}$. The outstanding step here is a lower bound on the disk population for counts attained by actual tournaments. Arithmetic RH has an independently checked Lean proof. Its use below is **CITED**. [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) · [Independent proof verification](https://math.mit.edu/~drew/grh/) · [Prior Chan–Pak window reduction](../chanpak_window_endgame_20261123/README.md)

## Which walks give the Euler factors?

A prime is a positive-length closed walk modulo cyclic shift which is not a proper power. For undirected Ihara zeta impose non-backtracking also at the closing seam, and distinguish the two orientations. In the directed Mizuno–Sato convention one uses the supplied arcs and allows every primitive directed closed walk. For example an undirected edge has Ihara zeta 1, while two opposite directed arcs have directed zeta $(1-u^2)^{-1}$. Tournaments have neither loops nor opposite arcs, so every directed closed walk already satisfies the cyclic non-backtracking rule. [Mizuno–Sato](https://www.sciencedirect.com/science/article/pii/S0024379501003184) · [Sato's comparison, pp. 149–151](https://combinatorialpress.com/article/jcmcc/Volume%20050/vol-050-paper%2013.pdf#page=3)

With adjacency matrix $A$, let $P_m$ be the number of primes of length $m$. Splitting each rooted closed walk into repetitions of its unique prime gives the following identities, as formal series at zero.

$$
Z_T(u)=\prod_{[C]}(1-u^{|C|})^{-1}=\frac1{\det(I-uA)},\qquad
\operatorname{tr}A^m=\sum_{d\mid m}dP_d,\qquad
mP_m=\sum_{d\mid m}\mu(d)\operatorname{tr} A^{m/d}.
$$

The logarithm of the determinant gives the middle identity coefficient by coefficient. The closest repository precedent also gives the factorization over strongly connected components. Its corrected companion locates the first failure of simple-cycle recovery at length six. [THM-1926, strong-core zeta](../../../01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md) · [THM-1870, corrected cycle-count boundary](../../../01-canon/theorems/THM-1870-the-cycle-count-spectral-boundary-is-the-hamiltonian-length.md)

**Undirected graph RH (CITED).** For a finite connected simple $(q+1)$-regular undirected graph, $q>1$, the Ihara–Bass reciprocal determinant is $(1-u^2)^{|E|-|V|}\prod_\lambda(1-\lambda u+qu^2)$. Remove the displayed $1-u^2$ factors and the adjacency factors for $\lambda=\pm(q+1)$ when present. Each remaining quadratic has both roots of modulus $q^{-1/2}$ exactly when $|\lambda|\le 2\sqrt q$. This gives the Ramanujan equivalence, including the double-root endpoints. [Huang, §1](https://arxiv.org/abs/1905.13485)

**Regular tournament analogue (PROVED here from the trace).** Take outdegree $k>1$ at each vertex, so $|V|=2k+1$ and every indegree is $k$. Then

$$
\bigl(|\lambda|\le\sqrt{k}\text{ for every }\lambda\ne k\bigr)
\quad\Longleftrightarrow\quad mP_m=k^m+O_T(k^{m/2}).
$$

Such a tournament is strongly connected because a proper source component has strictly more outgoing than incoming arcs across its cut, contradicting balance. The eigenvalue $k$ is therefore simple. Since $A+A^*=J-I$ and $A$ commutes with $J$, on the orthogonal complement of the constants $A=-I/2+K$ with $K$ skew-Hermitian. All those eigenvalues have real part $-1/2$. There are no further peripheral eigenvalues. A directed triangle exists, so the period divides three, and a period of three would give real part $-k/2$ for the other peripheral roots. The proper divisors in the trace identity contribute at most $|V|\sum_{d\le m/2}k^d=O_T(k^{m/2})$. The remaining trace error is $\sum_{\lambda\ne k}\lambda^m$ with algebraic multiplicities. Its generating function has a pole at each distinct reciprocal nonzero eigenvalue since its multiplicity is positive. The Cauchy radius bound gives the reverse implication. This is the directed Ramanujan *bound* and allows strict inequality. [Lubetzky–Lubotzky–Parzanchevski, §§1, 6](https://arxiv.org/abs/1702.05452)

For example the cyclic tournament on five vertices with forward steps 1 and 2 has $|e^{2\pi i/5}+e^{4\pi i/5}|=2\cos(\pi/5)>\sqrt2$. In the seven-vertex tournament with forward steps $1,2,4$, each pair has one common out-neighbor, so $AA^*=2I+J$ and every nonprincipal modulus is $\sqrt2<\sqrt3$. Both have their nonprincipal poles on the shifted circle $|1+u|=1$, the image of $\Re\lambda=-1/2$ under $u=1/\lambda$.

## A four-vertex tournament contains the Farey fractions

**PROVED.** Use the arcs $0\to1$, $1\to2$, $1\to3$, $2\to0$, $2\to3$, $3\to0$. Mark each visit to 2 by $x$ and each visit to 3 by $y$, counting the closing vertex once per lap. All closed walks pass through 0. The first returns to 0 are $X=0120$, $Y=0130$, and $W=01230$. A closed orbit is a cyclic word in these three excursions. Its length and visit counts give the marked zeta

$$
Z(u,x,y)=\frac1{1-u^3 x-u^3y-u^4xy}.
$$

This follows either by the marked determinant or by expanding $-\log(1-u^3 x-u^3y-u^4xy)$ into cyclic words. For every $a,b\ge1$, $X^aY^b$ gives a prime of bidegree $(a,b)$ because the cyclic word has just one transition from $X$ to $Y$. On the axes the only primes are $X,Y$. In particular $XXYY$ is prime and $XYXY$ is a square with the same bidegree $(2,2)$. Primitivity of a graph orbit and visibility of its lattice point can differ.

Two quotients of the same marked zeta now have exact arithmetic meanings.

- **Disk.** Let $B$ be the set of bidegrees of primes, with multiplicities discarded. The usual number of signed integer pairs in the closed radius-$R$ disk, including the origin, is $1+4\lfloor R\rfloor+4\#\{(a,b)\in B:a,b>0,\ a^2+b^2\le R^2\}$. Keeping coprime bidegrees yields the visible points in the positive quadrant. Arc length alone identifies equal-length walks whose bidegrees have different Euclidean norms, for example $X^3Y$ and $X^2Y^2$.
- **Farey.** Take the distinct positive slopes $b/(a+b)$ of primes with $a+b\le N$. They are exactly the reduced fractions in $(0,1]$ of denominator at most $N$. Each fraction $j/q$ in the interior has the prime witness $X^{q-j}Y^j$, and $Y$ supplies the endpoint 1. At each reduced denominator $q$, the sum of $e^{2\pi i j/q}$ over its coprime numerators is $\mu(q)$ by divisor inversion. Thus the exponential sum over **distinct slopes** equals $M(N)=\sum_{q\le N}\mu(q)$. Its bound $O_\varepsilon(N^{1/2+\varepsilon})$ for every $\varepsilon>0$ is equivalent to classical RH. Four vertices are minimal for this construction because every tournament on at most three vertices has at most one prime orbit. [Landau's 1924 paper in translation, §5.4](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/farey.pdf)

This tournament has exactly five Hamiltonian paths. Its slopes encode all Farey denominators even though its Hamiltonian-path count is fixed. Likewise, the earlier determinant-seven Farey filter lives on a different graph and loses its square-root bound at prime 433. [Earlier Farey filter and hostile example](../chanpak_rh_absolute_geometry_20261124/FAREY-SPECTRUM.md)

## Recovering the Hamiltonian statistic from prime cycles

**PROVED.** Now give *every* vertex its own variable. Put $D=\operatorname{diag}(x_v)$ in the commutative ring $\mathbb Q[x_v:v\in V]/(x_v^2:v\in V)$ and write $Z(D)=\det(I-DA)^{-1}$. Then the following coefficient recovers the full Hamiltonian-path count.

$$
 H(T)=[\prod_{v\in V}x_v]\ \prod_{v\in V}(1+x_v)\,\frac{Z(D)}{Z(-D)}.
$$

Indeed, $1+\mathbf1^t(I-DA)^{-1}D\mathbf1$ enumerates the empty walk and all directed paths by their vertex sets, since any repeated visit vanishes. The determinant lemma converts it into $\det(I-DA+DJ)/\det(I-DA)$. The tournament identity $J-A=I+A^t$ gives a numerator $\det(I+D)\det(I+DA^t)$, using $(I+D)^{-1}D=D$. Transposing and using $\det(I+AD)=\det(I+DA)$ proves the formula. Equivalently, the prime factors surviving the ratio are $1+2\prod_{v\in C}x_v$ for odd simple directed cycles $C$. A product survives exactly for vertex-disjoint cycles. The factors $1+x_v$ fill unused vertices. This recovers the Grinberg–Stanley odd-cycle packing formula directly from the marked zeta. [Grinberg–Stanley](https://arxiv.org/abs/2307.05569) · [Earlier square-zero cycle inventory](../squarefree_cycle_inventory_20261019/SQUAREFREE_CYCLE_BRIDGES.md) · [THM-924, walk reciprocity](../../../01-canon/theorems/THM-924-walk-reciprocity.md)

**FINITE-EXACT obstruction.** At order six, masks 73 and 83 in the checker's lexicographic pair convention have the same scalar zeta and respectively 13 and 17 Hamiltonian paths. All prime counts $P_m$ agree. Both have four triangles and two pentagons. Only the second has a disjoint pair of triangles, contributing the extra $2^2=4$. Their common reciprocal zeta is $1-4u^3-3u^4-2u^5$. Source padding gives a collision at every larger order. [THM-1780, corrected spectral boundary](../../../01-canon/theorems/THM-1780-H-leaves-the-spectral-ladder-at-n6.md)

There is also a simultaneous obstruction for both graph zetas. Two doubly regular tournaments on 19 vertices have different Hamiltonian-path counts, the same directed zeta, and the same Ramanujan Ihara zeta on the bipartite incidence graphs of their arcs. The same investigation gives strong cospectral pairs whose ratio of path counts grows without bound. The squarefree ratio above agrees with its independently derived marked formula. [Strong cospectral lifts and the order-19 incidence graphs](../ihara_mizuno_sato_marked_heights_20261130/README.md)

Run the independent integer controls from this directory with `python3 check.py` or `python3 -O check.py`. The [checker](check.py) compares 1,241 primitive orbits through visit cost ten with the determinant expansion, checks odd-cycle packings against Hamiltonian paths on all 1,099 labelled tournaments through order five, and verifies 90 exact gcd-filtered disk identities. The disk estimates use limits and transforms. [Gauss disk and joint RH criterion](CIRCLE.md)
