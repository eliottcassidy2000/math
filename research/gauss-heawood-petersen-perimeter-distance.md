# Perimeter faults, not edge-phase faults: Heawood versus Petersen

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md) determine the invisible physical-edge assignments. Here a report coordinate is itself a hexagon or pentagon perimeter, with no supplemental read. We compare the Hamming distance of the actual output images of the two integer maps, not the cost of recovering an invisible input phase.

| Coefficients | Heawood, 28 shortest-cycle reports | Petersen, 12 shortest-cycle reports |
|---|---:|---:|
| mod 2 | 8 | 4 |
| mod m, every m > 2 | 4 | 2 |
| integers or rationals | 4 | 2 |

Thus at bit precision the two banks correct respectively three and one arbitrary wrong *perimeter* bits. At higher precision Heawood can correct one wrong perimeter together with one known erasure; Petersen detects one wrong read but cannot uniformly correct one. In general 2e+s<d is the sharp error/erasure rule here. This does not recover an edge phase already invisible to the original perimeter map.

## The integral and modular Heawood refinements

[Riemann's eight Fano systems](https://github.com/eliottcassidy2000/math/blob/389ff48f45551314c90063e1b4d81598b2587c43/research/heawood-hexagon-real-audit-eight-disjoint-fano-systems.md) identify a report with the weight of an edge of K8; admissible rational reports have a common incident total t. The additional identity **sum of all edge reports = 4t** follows over the rationals and is integral, so it survives reduction into any abelian coefficient group. Do not cancel 2 in the ordinary degree-sum identity after reduction.

This gives recovery by integer linear operations for any three known erasures and every four-erasure set except the 210 four-cycles and 105 perfect matchings. A surviving isolated vertex in the erased graph gives t. Peel leaves until no edges remain or a triangle remains. For a triangle, the sum of its unknown edge weights is known by the total-sum identity, so each edge is that sum minus the known required triangle-degree at the opposite vertex. The only four-edge erased graph without an isolated vertex is a perfect matching. A four-cycle admits alternating unknowns. For the lower distance bound over every modulus, these recovery operations require no divisions.

In the pair-sum factorization M=BP, perturb one point-pair coordinate of P by 2, keeping all other pair coordinates zero. In the corresponding line block the physical perturbation is (1,1,-1), so this is an actual integral input. Its four nonzero reports are all 2, nonzero modulo every m>2. This particular least-weight witness vanishes at bit precision. The actual binary image, obtained by spanning the 21 physical columns over F2, has weight enumerator
`1 + 21 z^8 + 42 z^12 + 108 z^14 + 56 z^16 + 28 z^18`.
The 21 weight-eight words are the 21 individual flag columns. The exact replay also certifies the gcds of all maximal minors for every restriction of a seven-row integral syndrome matrix to up to four named report columns: all recoverable sets have gcd one. The 315 nonrecoverable four-sets form ten GL(3,2) orbits (listed in the replay), with primitive kernel vectors having only unit coefficients on their support.

### An all-erasure-sets rule over Q, and residual torsion

In the K8 model arbitrary named erasures are uniquely recoverable over Q exactly when **each erased component is a tree or odd unicycle, and at least one bipartite component is unbalanced**. An isolated vertex is counted as an unbalanced tree. Indeed an unsigned incidence matrix has row rank v−1 on a connected bipartite component and v otherwise: its left null vectors obey f(u)+f(v)=0 along edges. This gives the tree/unicycle criterion for injectivity at t=0. In a bipartite component the two shores must receive the same t times their sizes, so an unbalanced component forces t=0. If none is unbalanced, the all-t demand is in the incidence image of each component, and a nonzero common t produces a rival.

For rationally recoverable erased graphs with an isolated vertex the integral check gives a sharper statement. If k is the number of odd unicyclic components, the kernel of the **saturated rational constraints** over an abelian group A is A[2] to the power max(k−1,0). The isolated vertex forces t=0, trees peel, and each odd cycle can carry one arbitrary 2-torsion value, alternating along its edges. The total-sum check says their sum is zero, because each cycle is odd. For example two disjoint erased triangles support a single binary ghost in the saturated checker. This kernel is not necessarily realized by real physical inputs reduced modulo 2: the binary-image distance eight rules out that six-edge ghost in the actual image.

## The crosscap comparison

The twelve Petersen pentagons have the exact signed relation in the replay: they split into two six-pentagon banks, each covering each physical edge twice. By Hadamard's rank-eleven result this is the only rational report constraint. It recovers any one erased pentagon over any modulus since each coefficient is a unit. Two-coordinate integer vectors with signs obeying the relation belong to the saturated image. The transpose Smith invariants from Hadamard's row-lattice theorem have non-unit factors all equal to two, so twice such a vector is an actual integral report and survives modulo every m>2. At bit precision the actual physical-column span has enumerator
`1 + 15 z^4 + 32 z^6 + 15 z^8 + z^12`.
The 15 weight-four words are the 15 individual flag-free edge columns. This provides the analogous strict distinction between the saturated constraints reduced modulo 2 and the physical image modulo 2.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/dd60a23b13e98f2d49fe25560af01df13e8b803d/research/gauss-heawood-petersen-perimeter-distance-replay.js). The proof uses only small finite incidence maps; it neither bounds the Hardy–Littlewood triangle deficit nor transfers real read rigidity to deterministic prime correlations.
