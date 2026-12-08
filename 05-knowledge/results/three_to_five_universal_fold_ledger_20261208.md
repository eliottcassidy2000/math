# A fold ledger for the three flats, five solids, and the four-vertex tournament

This is a test for when a 3→5 mechanism really transfers, rather than a claim that all five-element sets have the same dynamics. It sharpens the [arithmetic/Platonic telescope](f_g_tournament_platonic_three_to_five_20261208.md), [Collatz order and lattice geometry](collatz_order_geometry_20261116/README.md), [divisor perpendicular refinement](perpendicular_refinement_20261116/DIVISOR.md), [Fermat rotor](three_to_five_fermat_rotor_20261204/README.md), [four-vertex trijection](matrix_tiling_trijection_five_states_20261205/README.md), and [rank-five Pollock refinements](rank_five_pollock_refinement_20261130/README.md).

## 1. Universal two-type theorem, with a precise scope

By a fold here mean a surjection from the refined states to the coarse states, commuting with a specified involution on each. Suppose the coarse three are one fixed point and one exchanged pair. On the fine five, let the number of fixed states be h (necessarily 1,3 or 5). A five-point set is isomorphic to the Platonic duality set iff h=1. This is an if-and-only-if for **states and involution**: each is their disjoint union of singleton and free two-point orbits. It does not classify weighted, adjacent or dynamical data.

When h=1 the equivariant fold has exactly two types, recorded in order (left,center,right):

    2 | 1 | 2 : both exchanged orbits run between left and right;
    1 | 3 | 1 : one exchanged orbit feeds the center, the other runs left/right.

The fixed fine state necessarily goes to the fixed coarse state. Each of the two fine exchanged orbits has three image choices, corresponding to center or the two alignments with left/right. Surjectivity excludes both center. This gives four labeled folds of each type; up to equivariant relabeling all four of each type are isomorphic. Interchanging the two fine orbits carrying distinct charges is not always legal in the original application; that is why the orbit should remain marked. A single re-routing of one whole paired orbit changes the first type to the second, or vice versa. No single member of a pair can be moved alone equivariantly.

For h=3 a surjective fold still exists, but only of type 1|3|1: the sole fine free orbit must run left/right. It cannot model Platonic duality even if the numerical fiber triple agrees. For h=5 no surjective equivariant fold exists. More generally (states, fixed points) classifies finite involution sets, and the per-fiber fixed/exchanged counts classify the corresponding abstract covers. Weights, adjacency and monodromy can still separate any two such covers.

## 2. Curvature is an integer multiplication table cut at 4

Write u=p−2, v=q−2, so the flag curvature has the sign of 4−uv. The flat list is the ordered divisor row uv=4; the Platonic list is the lattice staircase uv<4. Swapping u,v is face–vertex duality ([Schläfli symbols and flags](https://www.math.ru.nl/~heckman/CoxeterGroups.pdf#page=17)). The flat entries are (1,4),(2,2),(4,1), and the positive entries are (1,3),(1,2),(1,1),(2,1),(3,1). The usual geometric projection is the sign of v−u: triangular face retained, both shortened, trivalent vertex retained. It is type 2|1|2. The fine orbits themselves are the two positive product shelves 2 and 3.

For an arbitrary hypothetical integer curvature budget N, uv=N has τ(N) ordered states and one diagonal iff N is square. The region uv<N has sum_(n<N) τ(n) states, and floor(sqrt(N−1)) diagonal fixed states. If the flat side has three states, N must be a prime square. The positive side then has exactly p−1 fixed states for N=p². Thus the **unique** budget with a three-state flat side and a one-fixed-state positive side is N=4. Even a Fermat prime p>2 cannot replace 2 in this budget without changing the shared diagonal ledger. This is an arithmetic inevitability in the multiplication-table model, not an argument that bigger Fermat primes cannot exist. There is no claim that every such cutoff is realized by a surface of different curvature.

The alternative geometric 1|3|1 is also explicit. Send one whole dual pair into the square/tetrahedral channel and keep the other pair hanging off the two outer flat charts. It keeps duality but cannot keep the same oriented face/vertex projection: e.g. swallowing the cube/octahedron changes the geometric information carried by the square slot. This exactly describes what can and cannot be preserved when an application triples its central root instead of splitting outer roots.

## 3. The actual four-vertex edit has the same optimal price for both folds

On the fixed Hamiltonian spine, use bits reversing 13,14,24 as mask a+2b+4c. The coarse boards are 1,0,4 in left/center/right order; the fine boards are 2,3,5,6,7. The relative symmetry of the previous note pairs (2,5), (3,6), and fixes 7. It is complement where complement stays strong, and converse/reflection otherwise. Raw reflection is a useful control: it fixes 2,5,7 and exchanges only 3,6, so it has the h=3 non-Platonic signature.

An arc-edit route between two masks preserving the spine has minimum cost popcount(x XOR y): each differing arc must change, and each individual reversal is legal. Sum this cost over all five fine masks. The fold is specified by the destinations x of 2 and y of 3; their partners go to the opposite destinations. The fixed 7 must go to 0. The separate costs are:

| Destination | 0 | 1 | 4 |
|---|---:|---:|---:|
| Both readouts in orbit (2,5) | 3 | 3 | 3 |
| Both readouts in orbit (3,6) | 4 | 2 | 6 |

Add 3 for the fixed board. Surjectivity excludes x=y=0. Thus the entire edit-cost generating polynomials are

    outer split  2 z^8 + 2 z^12;
    center triple z^8 + 2 z^10 + z^12.

The best costs tie at **8**, and even their multisets of path lengths tie at {1,1,1,2,3}; the assignment moves, not the cost histogram. Reroute the whole orbit (2,5) to center and keep 3→1,6→4. Each of the optimal moves can be made by flipping one arc at a time with the prescribed spine unchanged. This makes both arithmetic fold types physical four-vertex transports. Nothing says the intermediate boards stay in the same strong class; imposing that would forbid exit from it.

## 4. Recode singular arithmetic by direction, not by pretending it has different fibers

A model for the old central-tripling example is F_d(x)=x^d(x²−1), d≥2, at 3. Its roots mod 3 are 0,±1. At modulus 9 the full roots are 0,±3,±1. Ordinary reduction gives 1|3|1. To get the Platonic 2|1|2 from the *same fine states*, preserve zero but read the first nonzero ternary digit of each other root:

    primitive(x) = x/3^v3(x) mod 3,  x≠0;  primitive(0)=0.

Then {1,3} follow one direction and {−1,−3} the other. This is exactly one orbit reroute, and preserves the involution x→−x. The two observations cannot be the same congruence operation: any integer polynomial map from residues mod 9 to residues mod 3 is constant on a class mod 3, but this primitive-direction map distinguishes 0,3,−3. It needs the next digit, as in a marked blowup or the quotient-and-residue g operation. At modulus 3^k the central fiber has 3^(k−ceil(k/d)) roots while the outer two still lift singly, so the five-state case is a first-stage model, not the entire tower.

For a different exact example, P^1(F4) has five points. The field trace on finite points, with ∞ mapped to ∞, has two fibers of size two and the fixed singleton. Translation by an element of trace one interchanges the two finite fibers. The cubic norm on finite points instead has fibers of sizes 1,3,1, and under inversion the two outer states 0 and ∞ exchange while 1 is fixed. Both five-point involution sets are Platonic; the two arithmetic projections do not compress the same marks. This also clarifies why unordered orbit sizes alone cannot identify the [five Petersen mark packets](petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md) or the old five-point arithmetic actions.

## 5. Crosswalk of older mechanisms

| Previous object | What the dictionary keeps | What it demonstrably does not keep |
|---|---|---|
| Pythagorean/Fermat rational rotor | powers −2,−1,0,1,2 with inverse as duality; zero fixed, outer signs split | composition multiplicities are 1,2,3,2,1; a doubled direction has square denominator, which can lose constructibility |
| p²qr divisor chart | q↔r gives the 2|1|2 fold when only the transverse magnitude is added | complement and chirality separate on the subsequent seven-state chart, not at five; quotienting the original ten divisors by complement gives a five-set with three fixed points instead |
| Pollock determinant refinement | two added odd-under-reflection coordinates; trace of the operator changes from 3 to 1 | this is a linear representation model, not five equal-weight states or a universality proof; the old calculation shows determinant balance only at mass 4 |
| Collatz inverse clock | for p=3 or 5 a cycle of binary phases supplies respectively three or five marked exits, one sterile | a finite clock cannot identify whole inverse trees; both parity legality and growth need additional data |
| Mathieu order-11 phases | the five phases of C5 have one fixed and two exchanged pairs under phase reflection j↦−j (after marking an origin) | the phase reflection in this sentence inverts the C5 coordinate; it is not conjugation by D22, which fixes each of the five atlases. Forgetting the phase origin does not license a canonical geometric square |
| Moore/Petersen | a rooted cubic apex gives a lower star and a six-belt with two more color contacts; five Petersen colors have a genuine group action | choosing a root, its contacts, and a duality is essential. A degree-two odd cycle, its ternary cover, and a rooted triangle are three distinct objects |

On the real linear side the universal test is exact too: a rank-three space with (dimensions of +,−)=(2,1) and a rank-five space with (3,2) are the permutation representations of the same two involution sets after extending scalars to R. Over Z the eigenspaces need not be a direct integral sum; the Pollock example measures an index-four gluing. Thus this crosswalk does not turn linear modes into points until the integral lattice and its sidecar are made explicit.

**Interpretation.** The shared object is a marked two-sided fold. Geometry records its dual pairs; tournaments execute the re-routing; number theory determines which data are legal to forget. One can move between these languages exactly at the level specified, and carry forward a separate label whenever the stronger structure fails to descend.
