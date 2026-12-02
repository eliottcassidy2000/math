# An effective finite-depth reduction for one extra unit speed

**PROVED intermediate reduction.** The [eight-speed theorem](EIGHT-SPEEDS.md) subsequently closes the entire septimal question and gives a smaller deep-clock bound for all odd primes. The template construction below records which parameters can persist as a clock grows.

 Fix an odd prime $p$. At threshold $1/(2p)$, call a collection *exceptional at depth* $k\ge2$ if $p+1$ unit speeds block every primitive time of denominator $p^k$ and no $p$ of them do. There is an explicit $K(p)$ such that either every depth $k\ge K(p)$ admits an exceptional collection or none does. In fact the same finite list of integer templates decides every one of these depths. For $p=7$ one can take **$K(7)=185$**. Thus the all-depth eight-speed question reduces to the finite depths $2\le k\le185$. The [exact search](LRC.md) covers $2\le k\le5$ and the subsequent overlap proof supplies the other depths. The upper bound is a depth cutoff for this specific clock problem, and its finite search space is large.

Define the integers and density lower bound
$$
 B_0=16p^2,\qquad \gamma=(6p B_0^2)^{-1},\qquad B=32p/\gamma,
 \qquad H=\lfloor\log_p B\rfloor .
$$
Take $K(p)$ to be the first integer $k$ for which $p^k>\max((4B)^2,2p^{2H} B^{2p})$. The proof controls two-speed correlations, finds a connected graph of short arithmetic relations, and then replaces the growing clock by a fixed union of closed arcs.

## Pair intersections on a deep clock

Put $N=p^k$ and $I=(-1/(2p),1/(2p))\subset\mathbb R/\mathbb Z$. For unit speeds $w_i,w_j$, the fraction of primitive numerators bad for both is the mass in $I^2$ for the phase pair. Rescale the numerator by $w_i$ and write $r=w_j/w_i\bmod N$. Put
$$
 \Lambda_r=\{(x,y)\in\mathbb Z^2:y\equiv rx\pmod N\},\qquad
 b=\min_{0\ne u\in\Lambda_r}\|u\|_\infty .
$$

**Large $b$.** For any $D\ge16p^2$, if $b\ge D$ and $N\ge (4D)^2$, the fraction is at least $1/p^2-8/D$. The lattice has determinant $N$ and $b\le\sqrt N$: among $\lfloor\sqrt N\rfloor+1$ distinct residues $rj$, some circular gap is at most $N/(\lfloor\sqrt N\rfloor+1)$. A shortest vector $u$ is primitive in the lattice and extends to a basis $u,v$. Reduce $v$ by $u$ in the coordinate where $|u_i|=b$ to make $|v_i|\le b/2$. The determinant equation bounds the other coordinate by $N/b+b/2$.

In phase units the cells of the lattice $p\Lambda_r/N$ therefore have sup-norm diameter at most
$$
 \delta=p(3b/(2N)+1/b)\le2p/D .
$$
Here area gives a counting bound without assuming independence. Work on the torus of period $p$ in each coordinate, on which these cells tile since $N\mathbb Z^2\subset\Lambda_r$. Each coset of $p\Lambda_r/N$ has a uniform grid. Couple its grid points to uniform area by adding a uniform vector in an anchored fundamental parallelogram. The sup distance is at most $\delta$. After projection modulo one, every point of the concentric square of side $1/p-2\delta$ therefore couples to a grid point of $I^2$ up to a null boundary. Take the uniform mixture over those cosets in $\Lambda_r/N$ whose first integer numerator is nonzero modulo $p$. Projecting gives exactly the uniform primitive clock, since this projection from the larger torus has a constant fiber size. The mass is at least $(1/p-2\delta)^2\ge1/p^2-8/D$.

**Every pair from different signed parents.** For $N\ge(4B)^2$, if $r\not\equiv\pm1\pmod{N/p}$ then the common bad fraction is at least $\gamma$. The preceding bound with $D=B_0$ suffices if $b\ge B_0$. Otherwise write the shortest vector as $p^e(a,c)$ with $\gcd(a,c)=1$. No prime different from $p$ can divide both shortest coordinates, since division by it would give a shorter lattice vector. Both coordinates are nonzero as $b<N$, and $a,c$ are units modulo $p$ by the congruence. Scaling the speed pair by $a$ gives
$$
              (a,c+hN/p^e)\pmod N .
$$
For $e>0$, $h$ is a unit modulo $p$, by minimality of the shortest vector. Conditional on a primitive numerator $t\equiv v\pmod {p^e}$, the phase pair runs through $(az,cz+hv/p^e)$ with $z=t/N$ on a mesh of spacing $p^e/N$. Choose $v$ with $ahv\equiv1\pmod {p^e}$. As $z$ varies continuously the line is exactly $aY-cX=1/p^e\bmod1$, since $(a,c)$ is primitive. This line has a point with
$$
          |X|=|Y|=1/[p^e(|a|+|c|)]\le 1/(3p)
$$
by choosing the signs to add. The one case that could violate the inequality is $e=1$ and $|a|=|c|=1$, which would give the same signed parent. If $e=0$, use the line through the origin and instead condition on $t\equiv1\pmod p$.

An open interval in $z$ of length $1/(3pB_0)$ centered at the chosen point on the parametrized line stays inside $I^2$, because $\max(|a|,|c|)<B_0$. The conditioning class has weight at least $1/B_0$, and its mesh is at most $B_0/N$. Its fraction in that interval is at least the length minus the mesh, hence at least $1/(6pB_0)$ at our cutoff. This proves the stated $\gamma$.

## Connectivity forces a bounded shape

In a cover by $p+1$ masks, each last-digit fiber of primitive time has $p$ points. Every mask takes one point there. Thus exactly one point is covered twice, all the others once. Summing all unordered pair intersection fractions gives exactly $1/p$. The signed classes of an exceptional collection are distinct: a repeat could be dropped without damaging coverage. By the [seven-speed theorem in its general prime form](LRC.md), $p$ speeds exhausting one signed parent would already cover the clock.

Connect $i,j$ when their lattice above has $b<B$ (symmetric in the two speeds). Across components each pair contributes at least $1/p^2-8/B$. If disconnected, there are at least $p$ cross pairs, with equality only for component sizes $p,1$. More than $p$ give a total exceeding $1/p$, since $B>8p^2(p+1)$. In the equality case, some pair in the size-$p$ component has different signed parents, or that component is a full parent. Its intersection contributes at least $\gamma$, while the total loss from the $p$ cross pairs is at most $8p/B<\gamma$. Both cases are impossible for an exceptional collection. The short-relation graph is connected.

Orient a spanning tree away from coordinate 1. For each directed edge $ij$ divide a shortest vector by its content $p^e$ to obtain
$$
        a_{ij} w_j\equiv c_{ij} w_i\pmod {p^{k-H}},
 \qquad 0<|a_{ij}|,|c_{ij}|\le B,\qquad p\nmid a_{ij}c_{ij}.
$$
Indeed $e\le H$ by the sup-norm bound. Scaling every speed by the same unit $(\prod a_{ij})/w_1\bmod p^k$ clears all tree denominators at once. At vertex $i$ the resulting small representative modulo $p^{k-H}$ is the product of the $c$'s on the root path and the $a$'s off it. There are $p$ edges. Consequently every exceptional list has the form, up to common unit scaling,
$$
       w_i=A_i+p^{k-H} C_i\pmod {p^k},
       \qquad 0<|A_i|\le B^p,\quad p\nmid A_i,\quad 0\le C_i<p^H .
$$
The finite range of $(A_i,C_i)$ depends only on $p$. It is harmless to keep every tuple in this range when testing.

## One depth decides the whole tail

For each primitive residue $u\bmod p^H$, form the closed arcs in the variable $z\in\mathbb R/\mathbb Z$ given by the $p+1$ conditions
$$
             \|A_i z+C_i u/p^H\|\le 1/(2p).
$$
The template covers the clock if and only if their union covers the full circle for every $u$. To prove the forward direction, an uncovered open arc has endpoints with denominators dividing $2p^H |A_i|$ for some $i$ at each end. Any positive gap between endpoints, including across the origin, has length at least $1/(2p^H B^{2p})$ by taking the least common multiple. The times $z=t/p^k$ with $t\equiv u\pmod {p^H}$ have spacing $p^{H-k}$, strictly less than this quantity at the stipulated $K(p)$. One of them would miss every mask. Conversely coverage by closed arcs implies strict coverage at each discrete time: a fraction of odd denominator $p^k$ can never have distance $1/(2p)$ from an integer.

Whether the template contains a full parent is also independent of $k\ge K(p)$. Equality of two speeds up to a specified sign at precision $p^{k-1}$ forces equality with that sign of their $A$'s, because $p^{k-H}>2B^p$ and $H\ge1$. Given that equality, compare their $C$'s modulo $p^{H-1}$ for parent equality, and modulo $p^H$ for child equality. Thus a template is exceptional at one of these depths precisely when it is exceptional at every one. This proves the cutoff claim. For $p=7$, $B_0=784$, $B=5{,}782{,}683{,}648$, $H=11$, and exact integer comparison gives $K=185$.

The bounded template retains one integer direction for each speed, a bounded number of last digits, and a circle to cover in each residue. The [completed overlap argument](EIGHT-SPEEDS.md) excludes every exceptional septimal template.
