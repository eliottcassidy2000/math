# 30,240, the dimension-56 Jacobian distinction, and automatic Moore completion balance

**Status:** Exact arithmetic/historical atlas, a new reduction and collision classification for the two-center Moore inverse, and an explicit distinction from Jacobian padding. Degree-57 existence remains open.

## What 30,240 is counting

The prime factorization is 30,240=2⁵·3³·5·7. The divisor sum is (63)(40)(6)(8)=120,960=4·30,240, so it is 4-perfect. Its decimal digit sum is 9; 30,240/9=3,360=4·840, so it is Harshad. The quotient is exactly the square progression gap in the [area-840 triangle work](../triple_15_112_113_20261201/ARITHMETIC.md): 97²,113²,127² have that gap. This numerical equality does not transfer the divisor-sum operation to the geometry.

The [Petersen support census](../moore_mazur_contacts_20261129/PETERSEN.md), [punctured Paley census](../f1_reciprocity_petersen_paley_20261130/README.md), and [adjacency-tiling atlas](../moore_diagonal_tiling_atlas_20261203/README.md) all count the same underlying orbit of marked Petersen copies on ten labels. Its size is 10!/120. The number of ordered quintuple selections from ten labels is also 10!/5!, but there is no S10-equivariant bijection between the two actions. The Petersen stabilizer is transitive on ten labels; the ordered-quintuple stabilizer fixes five. Stabilizers would be conjugate in an equivariant bijection, which is impossible here.

There are different old 30,240s: the [arithmetic ramification packet](../../../01-canon/theorems/THM-860-primitive-hamming-six-finite-ramification-reduction.md) uses it as a divisibility bound for one quotient, not a number of objects. The [order-seven spectrum](../n7_deep_spectrum_89.out) records 30,240 labelled tournaments of ordinary Hamiltonian count 31; the [odd-cycle-pack head census](../h21_structural.out) records 30,240 at (alpha_1,alpha_2)=(4,0), so these have H=9. I reconstructed the latter two as six rigid classes each, both a union of six free S7 orbits. They therefore do admit an equivariant bijection if no extra condition is required. But there is no one that uses one arc reversal per object. Using one representative of each H=9 class, the counts of arcs leading to each H=31 class are

    0 0 0 0 0 0
    1 0 0 1 1 0
    0 0 0 0 0 0
    0 1 1 0 0 0
    0 0 0 0 0 0
    0 0 0 1 1 1

Exactly half can be matched by a literal flip. The three zero rows forbid any larger matching. Choose a distinct nonzero column in each remaining row, and transport the chosen flips by S7. Rigidity makes those transported matches bijective on the chosen orbits. The auditor uses all fixed-spine seven-site frames, exact subset DP, direct cycle enumeration, and a canonical isomorphism test by outdegree refinement and individualization. This is a genuine example of equal counts and even equivalent actions failing to preserve a prescribed move.

## Three variables, 56 coordinates, and 56 symbols

[Alpöge's three-dimensional counterexample, independently checked in Isabelle](https://isa-afp.org/entries/Jacobian_Counterexample.html), has constant Jacobian determinant −2 and a fibre containing three distinct points. The elementary 56-dimensional example is F_3 times the identity on 53 coordinates. Its Jacobian is block diagonal, and the same three colliding points survive with identical inactive coordinates. A dimension-three map of generic fibre degree 56 is a separate notion; see the [explicit families and dimensional comparisons](https://arxiv.org/abs/2608.00222). The plane case is not addressed by padding.

The [Moore three-input function](../moore_recursive_ternary_rule_20261203/README.md) means three inputs over a 56-element set, not an algebraic map in three or 56 variables. Each transition acts on the entire alphabet. Adding passive fixed symbols breaks the one-step Latin condition, and preserving an old proper subalphabet by all transitions breaks transitivity. The dimension-56 geometric example therefore cannot be transplanted by padding.

There is still an exact derivative bridge. Put Phi(A)=A²+A on real symmetric matrices. For two distinct Moore completions A and A+D, the common Phi-value implies
    AD+DA+D²+D=0,
which is exactly dPhi_(A+D/2)(D)=0. For this quadratic map every collision exposes a nonzero derivative kernel at its midpoint; a constant-Jacobian counterexample has no such singular point. In fact at a hypothetical Moore A the derivative is already singular in the ambient symmetric matrix space: mixing a 7-eigenvector and a −8-eigenvector gives a zero direction. There are 1729·1520=2,628,080 such dimensions. This does not identify a nonzero legal binary edit.

## The subset-sum step is redundant

Use the [two-center inverse](../two_centers_23_133_seven_rail_20261203/README.md). The graph G has n=d²+1 vertices, no triangles or squares, degree cap d, and exactly m missing edges. Two centers u,v have deficits a,b with a+b=m; all other deficient vertices are m leaves of unit deficit.

The combinatorial classification still has two cases: all new edges are center-leaf; or add one center-center edge and one leaf-leaf edge and then reduce to the first case. For the first case, check legal single-edge distances, pairs of leaves at distance at most two (they require opposite centers), and possible crossed squares between the centers. After these checks, making any proper two-coloring compatible with the forced leaf choices adds exactly m edges and introduces no triangle or square.

**No subset sum is needed to fill a and b.** If B is the resulting graph, the total degree of B is nd. In a graph with no triangles or squares each ordered pair of distinct vertices is served at most once by an edge or nonreturning two-step path, so
    sum deg_B(x)² ≤ n(n−1)=nd².
Cauchy gives the opposite inequality because the sum of degrees is nd. Equality forces every degree to be d, including both centers. Thus any permitted coloring automatically has the correct allocation. It also gives a diameter-two Moore graph. In the second case enumerate the exceptional pair of leaves, check both new edges, and apply exactly the same simplified algorithm to the remaining leaves. This removes the numerical search rather than speeding it up.

## The only free component is K_(d−1,d−1)

Suppose two permitted assignments in the same pure branch differ. Let p=e_u−e_v and let z have +1 on leaves switched to u, −1 on leaves switched to v, and zero elsewhere. Balance, now automatic, gives equal nonzero numbers r of each sign and z perpendicular to p. The changing adjacency is D=p z^T+z p^T. From AD+DA+D²+D=0, if Dy=0 then DAy=0. Since A is symmetric, it preserves the two-space image of D. Hence Ap lies in span(p,z).

At u and v the values of Ap are −epsilon and +epsilon, where epsilon=A_uv. At each changed leaf the value is precisely −z_x, by the old assignment. Thus Ap=−epsilon p−z. At every other vertex, u and v have identical adjacency. The old graph has exactly 1−epsilon common neighbors of the centers, so
    d=r+epsilon+(1−epsilon)=r+1.
In particular the second completion is *exactly* the result of interchanging the two center labels in the first; this does not assert a symmetry of the original incomplete graph.

The changed leaves have conflict graph precisely K_(d−1,d−1). Two old neighbors of the same center had only that common neighbor, whose contacts were removed, so they are neither adjacent nor at distance two in the partial graph. An old neighbor of u and an old neighbor of v are either adjacent to each other already, or have their unique common neighbor away from the two centers. That route stays in the partial graph. A free connected bipartite component may be flipped independently after the crossed-square screens. Applying the preceding argument to that flip proves it is exactly this large complete bipartite graph.

Thus at d=57 a free component needs **112 leaves**, 56 on each side. At the proposed deficits 7 and 21, every component is forced if the instance is feasible. Even at full size within the pure case there can be at most one free component (only 114 leaves are possible), and at most two labelled completions, both the same abstract graph. The obstruction to 7/21 is finding feasible partial Moore data, not solving a knapsack of component weights. This is an exact result within the stated deficit profile; it is not a general construction or degree-57 nonexistence proof.

**Controls:** choose any two centers in Petersen or Hoffman–Singleton and delete their contacts with neighbors exclusive to one center, retaining their possible mutual edge and common neighbor. For all 45 unordered pairs in Petersen and all 1,225 in Hoffman–Singleton the replay gives exactly two completions and respectively K_(2,2) and K_(6,6). It also checks forced completions on smaller randomly chosen controls. Replays: node moore.js and node orbits.js.
