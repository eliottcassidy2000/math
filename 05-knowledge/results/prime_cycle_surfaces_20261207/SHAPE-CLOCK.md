# From five prime polygons to five Platonic sequences and five Fermat return levels

**PROVED.** For a regular convex solid $P$, remove one vertex in the *vertex count* and let $s=V(P)-1$. The regular $s$-gon is the unique polygon with the same first $h$-coefficient as the pulled solid. For the five Platonic solids these are precisely the prime polygons $3,5,7,11,19$. They have the same peak $h$-coefficient as the associated solids. Use this common peak $d$ as the extension degree of a binary norm circle, or equivalently ask for a new returning odd prime at the dyadic clock tick $2d$ on the folded Berggren tree. The order of the circle and that unique new prime agree in every row.

| Solid $P$ | $s=V-1$ | Pulled $h$-vector (trailing zeros omitted) | Peak $d$ | First-return tick $2d$ | Norm-circle order and new tree prime $2^d+1$ | Historical Pollock budget $V+1$ |
|---|---:|---|---:|---:|---:|---:|
| Tetrahedron | 3 | $(1)$ | 1 | 2 | 3 | 5 |
| Octahedron | 5 | $(1,2,1)$ | 2 | 4 | 5 | 7 |
| Cube | 7 | $(1,4,1)$ | 4 | 8 | 17 | 9 |
| Icosahedron | 11 | $(1,8,6)$ | 8 | 16 | 257 | 13 |
| Dodecahedron | 19 | $(1,16,10)$ | 16 | 32 | 65,537 | 21 |

This is a bijection with a specified invariant. The polygons and solids above carry the figurate sequences used in the Pollock problem. The table labels the historical proposed budgets; the all-target icosahedral and dodecahedral budgets actually required are 15 and 22. [Representation results](README.md#from-faces-to-pollocks-five-sequences)

## The lift is a discrete integral with one cubic correction

Use the pulling triangulation of a convex 3-polytope from a vertex. Its internal edges all meet the pull vertex. If $b$ counts those edges, then $b\le V-4$, since at least three other vertices are boundary neighbors of the pull vertex. The triangulated boundary has $3V-6$ edges. The $h$-vector of the pulled three-ball is $(1,V-4,b,0,0)$ by face counting. For a regular solid with vertex valence $v$ and face size $r$, $b=V-1-v(r-2)$. The fan triangulation of a convex $s$-gon has $h$-vector $(1,s-3,0,0)$. Equality of the linear terms is precisely $s=V-1$, and the peak in both cases is $d=\max(1,V-4)$. The degree-zero term naturally handles the tetrahedron. These statements about the peak hold for arbitrary pulled convex three-polytopes as well. [Chamber and $h$-vector calculation](../platonic_chord_fermat_fibres_20261204/README.md)

Let $p_s(n)=n+(s-2)\binom n2$ be the ordinary $s$-gonal number. The actual three-dimensional figurate number satisfies
$$
                 P(n)=\sum_{j=1}^n p_s(j)+b\binom n3
                 \qquad(n\ge1).
$$
Indeed the generating series of $p_s(n)$ starting at $z^{n-1}$ is $(1+(s-3)z)/(1-z)^3$. Summing in the height variable adjoins the fourth denominator factor, exactly the pyramid over that polygon. The pulled solid has an additional $b z^2$ in its numerator, contributing $b\binom n3$. Thus the prime polygon already recovers the first two rows of the Platonic sequence. Its first missing coordinate is the count of interior chords. In particular the dodecahedral sequence is the cumulative 19-gonal sequence plus $10\binom n3$. Both the matching and its correction can be read directly from the integer sequences. [Rooted figurate formula](SHELLS.md)

## Reading the same number on the ternary tree

For $q=2^d$, the kernel of the norm from $\mathbb F_{q^2}^*$ to $\mathbb F_q^*$ is cyclic of order $2^d+1$. On the Berggren tree the three actual slope branches are $2-1/x,2+1/x,2+x$. Advancing the doubling observation $e$ ticks preserves every reachable parent's set of distinct children exactly when $p\mid 2^e-1$: the accessible address $\infty$ has folded children $\{\infty,2\}$ and forces the condition. For dyadic $d$ the primes returning at $2d$ and absent at $d$ are exactly the divisors of $2^d+1$. Every entry in the sixth column is prime. This proves the claimed first-return correspondence, including the base polygon. It compares **prime cycle order and first return**, with the binary extension degree supplied by the geometric peak. The measured object on the tree retains the ternary branches; the doubling observation is a specified part of the comparison. [Tree return theorem](../nim39_fraction_dynamics_20261210/FERMAT-CLOCK.md)

The next allowed degree in the binary tower is 32; its norm-circle order has factors 641 and 6,700,417, and the next first-return tick has those two new primes. A regular 35-gon would be required to match this degree on the shape axis ($s-3=32$); a pulled three-polytope would need 36 vertices. Both an arbitrary 36-vertex polytope and the 35-gon are available, while the Platonic classification ends at 20 vertices. Primality, regularity in dimension three, and the odd-prime polygon condition all have explicit tests here. The construction gives no finiteness theorem for Fermat primes.

## Can the polygon be walked on the solid?

**FINITE-EXACT.** Delete any fixed vertex from each Platonic skeleton. The numbers of undirected Hamilton cycles in the remaining graph, in the order of the table, are **1, 4, 0, 240, 0**. The cube is bipartite. On the dodecahedron the length-19 polygon also requires a boundary diagonal. For both solids a *single* diagonal on a face avoiding the deleted vertex suffices, so it can be included in the boundary triangulation used to pull from that same vertex. There are exactly three admissible one-diagonal choices on such faces for the cube, and 33 for the dodecahedron. Thus all five prime cycles occur as actual simple cycles of the corresponding pulled boundary for a choice of diagonals. The minimum number of new edges needed in the cycle is respectively $0,0,1,0,1$.

The replay uses vertex transitivity to fix vertex zero. It enumerates all simple paths visiting the remaining vertices once, and tests closure in the original edge set, or at the two endpoints of each permitted extra face diagonal. A fixed first vertex and reversal convention count an unoriented bare cycle exactly once. For example, in the NetworkX dodecahedral labeling the nineteen vertices
$$
  1,8,7,14,13,9,10,11,12,16,15,5,4,17,18,19,3,2,6
$$
close with the single face chord $6\! -\!1$, on face $(1,2,6,7,8)$ away from zero. Run `python3 -B 05-knowledge/results/prime_cycle_surfaces_20261207/shape_clock.py` from the repository root. The degree-two Moore classification separately admits every odd cycle; cubic Moore branching at diameter at least two selects Petersen. Here the convex regular solid classification and its figurate $h$-vector supply the finite list. [Moore distinction and two figurate axes](SUPPORTS.md)

At the first-return stages the pair-disjointness graph on all accumulated prime labels is cubic of diameter two exactly at the five-label stage. Its five independent stars realize actual cubes in the dodecahedral double cover. This is a second geometric map that starts with the primes themselves. [Moore selector and the five cubes](../nim39_fraction_dynamics_20261210/FERMAT-CLOCK.md#from-five-prime-labels-to-five-inscribed-cubes-and-all-five-platonic-types)

## A second way the five simplex ranks supply the return clock

The additive shift on the binary monomial box of degrees $2,3,6,18,36$ has Jordan lengths $32,48,52,54,56$. Exactly one of these lengths is a power of two: 32, with multiplicity 140. Also $L^{32}\ne0$ and $L^{64}=0$, and only the largest-rank variable survives the Frobenius expansion of $L^{32}$. The exponent sets themselves therefore supply the terminal period in the table. [Full Jordan and Nim histogram theorem](../nim39_fraction_dynamics_20261210/SOCLE.md)

To realize that clock as a binary cellular register, choose a Jordan chain of that length and replace its zero boundary condition with primitive linear feedback. The resulting 32-bit shift visits every nonzero state once per cycle, a period of $2^{32}-1$. Marking a starting state turns this orbit into a cyclic clock. Its prime-order quotients are unique at each prime and have orders precisely $3,5,17,257,65537$. The nilpotent shift alone has no such periodic orbit: primitive feedback is the explicit added operation. Taking the longest chain instead would already introduce prime 127 since $7\mid56$.

There are $\varphi(2^{32}-1)/32=2^{26}$ distinct primitive feedback polynomials. Indeed these are primitive exponents modulo Frobenius, which acts by multiplication by 2. More precisely, after choosing one primitive element as origin, their parameter set is a torsor for
$$
 (\mathbb Z/(2^{32}-1))^*/\langle2\rangle
       \simeq C_2\times C_8\times C_{128}\times C_{32768}.
$$
The five CRT factors have orders $2,4,16,256,65536$; in each, 2 has order $2,4,8,16,32$, respectively, since the corresponding halfway power is $-1$. Choosing cyclic generators gives coordinates $(1,1,2,16,2048)$ for the element 2. Adjoining that relation to the diagonal relation matrix gives Smith form $(1,2,8,128,32768)$. The multiplicity of available feedback polynomials therefore changes the marking while preserving the five quotient clocks.
