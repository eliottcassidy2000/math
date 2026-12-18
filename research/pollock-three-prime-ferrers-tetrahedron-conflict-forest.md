# Three-prime Pollock zero fibers: the sign-cube conflict forest

**PROVED, local.** Let the labels be the unit core of a product of three odd prime-power rings with distinct primes greater than 3. A bank is the pullback of a bank on the three residue fields; repeated labels are permitted in the congruence problem and can be taken at distinct positive indices by adding periods. At half density, avoidance of the four-slot target (sum, depressed cubic sum) = (0,0) is decided by a small marked multigraph test on each compatible array of four magnitude cubes. This is not a representation of a prescribed positive integer by tetrahedral or octahedral numbers.

## From Ferrers rectangles to multigraphs

The [two-prime Ferrers classification and single-cube seed](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) gives the starting point. If an antipodal pair survives, use it twice; at half density an avoiding bank must therefore be an antipodal transversal inside each sign cube. Of the sixteen choices, a parity tetrahedron on its own gives a solution. The other fourteen types are six faces (fix one sign) and eight stars (Hamming distance at most one from a center). The old [matched-triangle reverse ledger](https://github.com/eliottcassidy2000/math/blob/e0fd6b907640a40f69a58554ed16b7ccc2c5a016/research/erdos600_reverse_packet_matching_and_cut_separation.md) suggests assigning each conflicted contact to the endpoint that can pay, rather than testing the three coordinates separately. Here that budget collapses to a forest test.

On four named slots, each coordinate selects one of the three perfect matchings: the matched slots must have equal magnitude and opposite signs at that prime. This list is complete because, under sum zero, the cubic sum is minus three times the product of the three pair-sums involving the first slot. Conversely any opposite matching gives both zero sums. Choose a magnitude for each of the two edges in each matching, allowing equality. This determines the four cube addresses, which may repeat. Put the three matchings on the same four slots as a colored multigraph. With three different matchings the graph is the tetrahedral graph K4. Keeping colors and parallel edges is essential when two matchings agree.

A face asks for a sign on just one incident edge; it cannot waive the request. A star asks for signs on all three incident edges and can waive at most one. An edge with two requests for the **same** sign is a conflict, since its endpoint signs must be opposite. Edges with fewer requests or opposite requests can always meet all requests and do not enter the test.

## Exact test

1. A conflict between two faces is immediately impossible.
2. Keep the conflicts between stars as an ordinary multigraph on the star slots, including isolated stars. Replace each face–star conflict by a stub at its star.
3. Every connected component must be either a tree with at most one stub or a unicyclic multigraph with no stub. Here two parallel edges form a cycle.

Indeed, a conflict must be paid by exactly one endpoint: give that endpoint the opposite of the sign it wants. Each star can pay once, and a face can never pay. In a connected star component on v vertices, the internal edges plus stubs must therefore number at most v. A connected graph has at least v−1 internal edges, giving exactly the cases above. Conversely, root a tree at its stub when present and let each non-root vertex pay for its parent edge; the root pays the stub if necessary. In a unicyclic component let cycle vertices pay around the cycle and let all off-cycle vertices pay for their parent edge. All other edges satisfy their requests. Each edge sign can be chosen independently using its paired incidence; this remains true when two magnitude cubes coincide, since occurrences are named and have independent sign choices.

The resulting local solutions lift to all powers simultaneously for pullback banks: choose a unit lift on one end of each matched prime-power pair and use its exact negative on the other, then use CRT and different period copies as needed. Conversely any prime-power solution reduces to a local solution. Thus the test over all magnitude assignments and all three matching choices is necessary and sufficient for an avoiding half-bank (in addition to the antipodal and single-cube tests). It does not give a compact global classification or a height bound. Testing a repeated-matching configuration by replacing its multigraph with a simple graph can incorrectly turn a cycle with a stub into a tree with a stub.

## The new tetrahedral gate

When all four cubes use stars and all three matchings differ, there are no stubs. The conflict subgraph of K4 can be paid if and only if it has at most four edges: every component on at most three vertices automatically passes, and a connected component on four vertices passes exactly at the stated threshold. Hence two compatible edges suffice, and one never suffices. This is sharp for actual labelled cube boards: give distinct magnitudes to the two edges of each color. Label the slots by the addresses 000, 011, 101, 110 (the other parity of box is equivalent). Centers can be selected independently and either endpoint request of each edge can be flipped independently. Thus every one of the 64 conflict patterns can occur; exactly 57 pass. Before this check, all four cubes separately avoid the zero target. The contribution is the joint seam, not the presence of the numeral four or a new Pollock global theorem.

### Finite replay

For the labelled K4, the following pseudocode compares the component criterion to all 64 edge-sign assignments. It gives the counts of feasible boards by number of star vertices as **876, 5248, 11904, 11520, 3648**, among 38,416 ordered boards. For four stars the feasible counts by number of conflict edges are 64, 384, 960, 1280, 960, 0, 0. This equals 64 times the binomial coefficient on six edges through the threshold, because each edge has two sign realizations for either conflict status.

```text
E = [(0,1,0),(2,3,0),(0,2,1),(1,3,1),(0,3,2),(1,2,2)]
types = [(7,s,1) for s=0..7] plus [(2^c,b*2^c,0) for c=0..2,b=0..1]
for (mask[v], center[v], budget[v]) in types^4:
    C = edges (u,v,c) with bit c requested by both masks
        and bit c of the two centers equal
    A[e] = endpoints v of e in C with budget[v] = 1
    hall = for every subset S of C: |union(A[e] for e in S)| >= |S|
    brute = some choice of one plus end per edge of E satisfies
        popcount((incident_signs[v] XOR center[v]) AND mask[v]) <= budget[v]
        for every v
    assert hall == brute
```

Compare [local vs global in the Pollock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/README.md): this replaces unseen sign assignments by a named local obstruction, but says nothing about how sparsely the admissible magnitude packets occur at the physical height of the target.

## Zero axes and mixed face–majority banks

The contemporaneous [sentinel-cube classification](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md) and [cyclic halfspace counterexamples](https://github.com/eliottcassidy2000/math/blob/ccd1a7fe45d859963011a19603039a578f3c6ba7/research/hardy-pollock-three-factor-zero-axis-tournament-classification.md) extend the test to the full residue product, including mixtures of faces and majority. Exclude the origin and choose one label from each other antipodal pair. Normalize the sign of each nonzero magnitude by the chosen label on its axis. On every sentinel cube, the necessary local forms are: an axis requests its positive sign, a two-support cube requests a positive sign in its preferred coordinate, and a three-support cube is either a positive face or a star centered at all-positive. The last two cases must obey the sentinel-cube compatibility with the tie directions. This does not force the same rule on every full-support cube.

Run the marked multigraph test allowing zero for either edge magnitude of a coordinate matching. Skip matchings that use the empty origin bank, and discard zero edges, which have no sign to choose. All remaining requests are now positive, so a conflict is exactly a nonzero edge requested by both endpoints. With the local sentinel forms imposed, absence of any passing marked graph is necessary and sufficient for global avoidance of the zero target, by the same constructive proof. This delivers an exact decision test for mixed face–majority fields without assuming a single separator or a single orientation for the choices on full-support cubes. On the pure majority subclass it is equivalent to the published directed-four-cycle criterion. In particular the allowed cyclic triangles from the two companion notes are not forced away by substituting acyclicity for the actual four-slot test.
