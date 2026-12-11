# Three convex shapes with the 19-gon clock and the least possible curvature defects

**PROVED.** Among convex simplicial three-polytopes with the 19-gon's peak clock, exactly three combinatorial types minimize the number of vertex links that differ from the flat triangular tiling. All three give identical unlabelled height-two and height-three report histograms, even when the polar reports are included. Mark any one exceptional vertex and play three independent shortest-path games to it. The resulting Nim values **3, 4, 2** distinguish the three types.

Each has $(V,E,F)=(20,54,36)$. Its peak $V-4=16$ gives the norm circle of prime order $65{,}537$, or the new prime at return tick 32 on the folded Pythagorean tree. In the polar the matching polygon has 35 sides, the peak is $32$, and the circle of order $2^{32}+1=641\cdot6{,}700{,}417$ is composite. The two vertex counts add to 56. Thus a single pair of polar face lattices realizes the last observed prime rung and the first composite rung. [Shape and tree clocks](SHAPE-CLOCK.md)

## The extremal condition and its flat double cover

Euler's formula for a simplicial sphere gives $\sum_v(6-r_v)=12$, where $r_v$ is vertex degree. Each individual summand is at most three. At least four vertices differ from degree six, and equality requires exactly four of degree three with every other degree six. This also permits a classification without a vertex bound.

Glue unit equilateral triangles along the given faces. The four exceptional vertices have angle $\pi$. Take the connected double cover of the sphere branched at the four points; it is specified on their complement by sending each small meridian to the nonidentity element of $C_2$. Riemann–Hurwitz gives a torus, now with angle $2\pi$ everywhere. Its complete flat universal cover is the Euclidean plane with its equilateral triangulation and triangular vertex lattice $L=\mathbb Z e_1+\mathbb Z e_2$, the basis meeting at $60^\circ$. The oriented torus deck group consists of translations: an orientation-preserving Euclidean isometry with nonidentity linear part has a fixed point. With the origin above a branch vertex the remaining involution is $z\mapsto-z$ on $\mathbb R^2/\Lambda$. Its four fixed points are $(\tfrac12\Lambda)/\Lambda$ and all are vertices, so $\Lambda=2M$ for a sublattice $M\subset L$. Conversely these half-turn quotients give the four branch vertices and an underlying sphere. A simplicial isomorphism lifts to the double covers and is an isometry of the equilateral tessellation, so the unlabelled types are sublattices modulo the triangular point group $D_6$ (order 12).

The dual graphs are the classical **trihexes** or $(3,6)$-fullerenes. The half-turn model and general enumeration of that larger class are known. Its published table gives four unlabelled types on 36 dual vertices, including the non-three-connected example. The local criterion below selects the three convex types and identifies their clock and game data. [Green and Li, half-turn classification](https://doi.org/10.1007/s00026-024-00722-1) · [Enumeration, Table 1](https://doi.org/10.61091/ars167-01)

### Which quotients are convex polyhedral triangulations?

Put $I=[L:M]$. The torus has $4I$ vertices and $8I$ elementary triangles. In the sphere quotient there are $2+2I$ vertices, $6I$ edges counted with multiplicity, and $4I$ triangles. For $I=1$ the quotient is the tetrahedral boundary. For $I>1$ the quotient triangulation is simple **if and only if $M$ contains no unit lattice vector**.

Indeed no edge projects to a loop: a unit step cannot lie in $2L$, and $2z+e\notin 2L$ for $z\in L$ and a unit $e$. Suppose the neighbors reached at $z$ by distinct units $e,f$ agree. Either $e-f\in 2M$ or $2z+e+f\in 2M$. In each case $e=f\bmod 2L$. The three unoriented unit axes have three distinct nonzero residues, hence $f=-e$. Now the first condition is $e\in M$ and the second is $z\in M$, precisely a branch vertex. At a branch vertex the two opposite rays are the same quotient edge. Elsewhere they are distinct incident edges; a unit in $M$ identifies their endpoints and gives parallel edges. A nonbranch vertex exists for $I>1$. In the absence of such a unit the graph is simple. The triangular surface then has no duplicate triangular face: two faces with the same three edges would use up both sides of each edge and form the whole connected surface, which has at least four vertices. A simple triangulation of the sphere is three-connected and thus convexly realizable by Steinitz.

Consequently **every even vertex count $V\ge8$ occurs** with the minimum four defects. For every $I\ge3$ take $M=\ker[(x,y)\mapsto x+2y\bmod I]$. The three unit-axis values $1,2,-1$ are nonzero. At $I=2$ every index-two lattice contains one unit direction. In particular every dyadic peak $2^m$ for $m\ge2$ admits a convex four-defect example, with $I=2^{m-1}+1$. Testing the clock alone leaves alternatives at arbitrarily large rungs.

## The three at index nine

At the 19-gon one has $I=9$. A lattice with quotient of exponent three is uniquely $M=3L$. The twelve remaining lattices are the kernels of surjections $L\to\mathbb Z/9$ modulo multiplication by units: there are $(9^2-3^2)/6=12$. Exactly three kernels kill one of the unit axes, one kernel for each axis. Among the nine admissible cyclic kernels, three have all three axis images nonzero modulo three. Normalize the values on $e_1,e_2$ to $(1,t)$; here $t=2,5,8\bmod9$, and the operations $t\mapsto1/t,1-t$ from permuting unit axes act transitively on them. In the other six kernels exactly one axis has image divisible by three. Move it to $e_2$ so $t=3,6$; swapping the other two unoriented axes sends $t$ to $t/(t-1)$ and exchanges these two values. Thus there are three admissible orbits including $3L$.

| Index-nine lattice type | Number of lattices | Distances from one exceptional vertex to the other three | Three-counter Nim value |
|---|---:|---|---:|
| $3L$ | 1 | $3,3,3$ | 3 |
| Cyclic quotient, one nonzero axis value divisible by three | 6 | $3,3,4$ | 4 |
| Cyclic quotient, all three axis values units | 3 | $2,5,5$ | 2 |

**FINITE-EXACT** for the distances, obtained by constructing all thirteen Hermite-normal-form quotients and running breadth-first search from every defect. The counts and completeness of the orbits also follow from the preceding proof. The lattice $3L$ gives the threefold edgewise subdivision of a tetrahedron. [Exact replay](trihex_clock.py)

## What the sensors and a single Nim mark can recover

In any nontrivial simple quotient the four branch vertices are pairwise nonadjacent since a unit between representatives in $M$ would lie in $M$. Hence exactly twelve triangular faces contain one exceptional vertex, with no face containing two. For a convex polytope the general polar height-three figure at a primal face $f$ is
$$
 S_f=5F-7-\sum_{v\in f}(r_v-2).
$$
The polar apex has $\sum_{v\in f}(r_v-1)-|f|$ cofacial neighbors: in summing face incidences around the boundary vertices, its edge-neighbors are the only repetitions. The interior-chord term and the cumulative polygon term now give the formula. In particular the following are the **same** complete unlabelled sensors on all three shapes.

| Solid observed | Height two at vertex links | Polar height three indexed by its faces |
|---|---|---|
| Simplicial solid | 4 readings of 3, 16 of 6 | 24 readings of 161, 12 of 164 |
| Its cubic polar | 36 readings of 3 | 16 readings of 87, 4 of 90 |

For any fixed Platonic $f$-vector with regular target valence $r$, face size $k$ and target face read $S_*=5F-7-(r-2)k$, the same formula yields the exact error identity
$$
                \sum_f(S_*-S_f)=\sum_v(r_v-r)^2 .
$$
Indeed $Vr=Fk=2E$ and $\sum_f\sum_{v\in f}(r_v-2)=\sum_v r_v(r_v-2)$. The identity applies to every polytope sharing that $f$-vector, including ones with signed individual face errors.

For the game mark one exceptional vertex. A counter at distance $j$ may jump any positive number of edges along a shortest path toward the mark. Its possible distances after a move are exactly $0,\ldots,j-1$, so induction gives Sprague–Grundy value $j$. Put independent counters at the three remaining defects and take their disjunctive sum. Translations by $M/2M\simeq C_2^2$ descend through the involution and act transitively on the four branch points. Thus every mark gives the same three distances and the table's Nim value. The six *unmarked* pair distances have XOR zero because each nonzero difference in this Klein four group occurs twice as an unordered pair. The single mark supplies precisely the information needed to separate these three types by this game.

## When a whole triangulated sphere can be uniformly subdivided

For a simplicial convex seed with $V_0\ge4$ vertices, frequency $n$ edgewise subdivision replaces each triangle by $n^2$ triangles, so $V=2+(V_0-2)n^2$. The resulting combinatorial sphere is again convexly realizable. At $n\ge2$ a dyadic peak $2^m$ consequently occurs exactly when $n^2\mid 2^m+2$ and $(2^m+2)/n^2\ge2$. Each allowed base size exists by repeatedly stacking a tetrahedron. For $m\ge2$ some nontrivial subdivision exists exactly when $2^{m-1}+1$ has a squared prime divisor. Every $m\equiv4\pmod6$ permits $n=3$.

Among the five observed degrees $1,2,4,8,16$, the sole nontrivial possibility is $n=3,V_0=4$ at degree 16. The exceptional convention $\max(1,V-4)$ adds no subdivided case at degree one since $n\ge2$ implies $V\ge10$. Even among all higher dyadic degrees, this remains the only nontrivial example obtained by uniform subdivision of a *simplicial Platonic* seed. For the tetrahedron one needs $n^2-1$ a power of two, forcing $n=3$ from the consecutive even factors $n-1,n+1$. For the octahedron the peak $2(2n^2-1)$ has an odd factor greater than one. For the icosahedron the peak is $2(5n^2-1)$; even $n$ gives an odd factor greater than one and odd $n$ gives $5n^2-1\equiv4\pmod8$, forcing $n=1$ for a pure power of two.

Reproduce the index-nine graph and game table with `python3 -B 05-knowledge/results/prime_cycle_surfaces_20261207/trihex_clock.py`.
