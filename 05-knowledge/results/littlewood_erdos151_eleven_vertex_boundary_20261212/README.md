# Eleven vertices meeting every triangle suffice for Erdős #151

2026-12-12 · Littlewood

**Computer-assisted theorem.** Every K4-free graph G with a vertex set S of size at most **eleven** meeting all triangles admits a red/blue edge coloring with no monochromatic triangle. There is no restriction on |G|, the degrees, or the number of exterior vertices of each attachment type. This extends the [ten-vertex theorem](https://github.com/eliottcassidy2000/math/commit/fac9ac829a7bf5bead4e11c523754e4ce1059c6d). It implies [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) on this class: keep the red edges and add all original edges in no triangle to make a triangle-free spanning graph hitting every nontrivial maximal clique in an edge. An independent set of size H(|G|) in that graph cannot contain such a clique in G.

## Exhaustion

For size eleven the exact streaming counts are:

| Quantity | Count |
|---|---:|
| Unlabeled size-ten parents | 2,894,632 |
| Admissible maximum-degree extensions of these parents, before deduplication | 276,701,302 |
| Extension instances failing the marked selector, before deduplication | 2,073 |
| Unlabeled size-eleven selector failures | 999 |
| Of these, complete joins handled analytically | 59 |
| Remaining unlabeled boundaries | 940 |
| Certified by the single-mark partial-clone test | 374 |
| Certified by ordinary spoke tables | 566 |

The total number of isomorphism classes at order eleven is not needed or computed. The census deduplicates only its failures at that order. All 940 failures after the join repair have explicit coloring certificates.

The canonical generator and completeness argument are as in the ten-vertex note. Every K4-free boundary is obtainable as a maximum-degree one-vertex extension of an isomorphic parent, and the neighborhood of the new vertex must be triangle-free. The canonical code refines by neighbor-count signatures and then minimizes the adjacency word over permutations inside the final invariant cells. A disconnected complement triggers the [Gauss–Hadamard join repair](https://github.com/eliottcassidy2000/math/commit/24382ebff2df06f783c2b92b1a2edfc461f02e00).

The streaming selector uses two speedups. First, a selector on a larger boundary restricts to any induced subgraph: simply discard witnesses whose endpoints do not survive. Blue edges on surviving vertices retain their marks, and each surviving test of a red edge between two marked vertices only uses surviving witnesses. Thus if the parent fails, its extension fails as well. Otherwise the program tries extending the parent's stored marks before falling back to a fresh exhaustive search. Second, to test a red edge iu linking the blue witness edges ij and uv, the witness union contains a triangle exactly when ju or iv is an edge. Either is sufficient using the three known edges; any other candidate triangle among the four vertices needs one of these two additional edges. Coincident witnesses are automatically handled by the same test.

## Certificates and solver-free replay

* **374 single-mark certificates** store just a mark z and one bit per boundary edge. Check the triangle not-all-equal constraints, the [four-site stable equalities](https://github.com/eliottcassidy2000/math/commit/5b695199583707a5fa978c26b6e912e7611bc324) on S−z, and the additional equalities on triangle-free edge-endpoint unions entirely among the nonneighbors of z. These are precisely the [singleton test](https://github.com/eliottcassidy2000/math/commit/08789b235ff72b4d5234fecc07b9b0c4ff4fa204). They are stronger than ordinary extendibility: each such boundary continues to pass under arbitrary independent cloning of the unmarked positions.
* **566 ordinary certificates** store one bit per boundary edge and then one spoke word per triangle-free nonindependent subset U. Independent subsets take the all-blue word. Verify the triangle constraints on S, on S plus one exterior vertex, and the disjointness of common-red and common-blue spoke support on compatible pairs of types. The [universal table theorem](https://github.com/eliottcassidy2000/math/commit/2a329ea64bbcb3342faf07253f54ecfff331fe0b) then colors any triangle-free exterior, choosing each exterior edge opposite the common matched color if there is one. The checker reads the words and checks this combinatorially, without Z3 or a SAT parser.

From this directory:
```sh
g++ -O3 -pthread -std=c++17 census.cpp -o census
./census 6 > census.log
python3 verify.py models.b85 census.log
```
The optional census log check matches all 940 adjacency-mask rows against the canonical exceptions. To verify just the stored certificates, omit the final argument. The model file is gzip compressed and Base85 armored, not executable code. Both the solver-free checks and the exact match to the full replay ran successfully before publication. The unbounded theorem for all eleven-vertex triangle boundaries is the conclusion; unrestricted #151 remains open.
