# Erdős 23 across the session archive

November 30, 2026. **OPEN.** Does every triangle-free graph on \(N=5n\) vertices admit a two-coloring with at most \(n^2\) monochromatic edges? Write \(\beta(G)\) for the minimum such count. Five cyclic independent sets of equal size, with all edges between successive sets, give \(\beta=n^2\). The general middle-density case is unresolved. For sufficiently large graphs, the published sharp bound holds in the two density tails at 0.2486 and 0.3197. Ferudun's preprint reports the sharp answer for every multiple of five through 200 vertices. Its finite flag-algebra certificate is used conditionally in two consequences below. [Challenge](https://conjectures.io/problems/erdos23-erdos-23) · [Balogh, Clemen and Lidický](https://arxiv.org/abs/2103.14179) · [Ferudun](https://arxiv.org/html/2606.28041v1)

## Results of the proof attempt

| Mathematical source | Operation that transfers | Conclusion and boundary |
|---|---|---|
| Graph decomposition and weighted extremal theory | Glue cuts at one prescribed vertex. Its neighbors are independent and can all be kept on the cheaper side at controlled cost. | **PROVED.** A connected counterexample must put more than \(30/31\) of its vertices into one block. **CONDITIONAL.** Ferudun's reported inequality further gives the conjecture for every connected graph with a cut vertex at orders \(5n\le3290\). [Block concentration](BLOCKS.md) |
| Convex geometry and a ten-vertex graph | Order Petersen class weights, expand against nested uniform measures, and verify both mixed and diagonal coefficients by integer cut mixtures. | **PROVED with finite certificate.** At normalized distance \(d\) in \(\ell^1\) from the nearest uniform induced pentagon, the deletion cost is at most \(1/25-d^2/10000\). The resulting slack pays for extra edges outside the template. [Petersen stability](PENTAGON.md) |
| Networks and odd-cycle geometry | After a maximum cut, price each deleted edge by the square of one plus its shortest crossing detour. Sum the inequalities obtained by flipping subsets. | **PROVED.** Ferudun's proposed stronger bound holds on weighted cacti and two-terminal systems of internally disjoint paths, and for unweighted rectangular-grid crossing graphs. **FINITE-EXACT.** Every maximum cut passes on all connected triangle-free graphs of orders 5–12. [Cut metrics, cacti, grids and census](NETWORK.md) · [Two-terminal proof](THETA.md) |
| Group representations and arithmetic geometry | Round a bottom eigenfunction taking fourth roots of unity to a sign at every group element. Reduction of cyclotomic unit distances gives another binary encoding. | **PROVED using a published spectral theorem.** Every triangle-free normal Cayley graph on a group of exponent dividing four has \(\beta\le15N^2/376\). The eight-vertex Wagner graph delimits exact rounding. A separate argument covers every finite unit-distance graph in \(\mathbb Q(\zeta_5)\). [Characters, phase compatibility and unit distances](METRIC.md) |
| Ising spins, coding theory and signed minors | A distribution of cuts separating each edge with probability at least \(4/5\) competes with the cut around a single independent neighborhood. | **PROVED.** This proves the target, with equality only at a balanced pentagon blow-up, for all homomorphic preimages of properly subdivided loopless graphs, among other classes. A middle-density example built on Hoffman–Singleton defeats a uniform rounding factor for the fractional odd-cycle cover, even after maximal triangle-free completion and blow-up. [Covering theorem and explicit obstruction](PACKING.md) |

The middle-density obstruction has 200 vertices and 5,802 edges. Its integral deletion cost is 50 and its fractional odd-cycle-cover cost is \(176/5\). The ratio \(125/88\) exceeds the factor \(4000/3197\) that would suffice to carry the fractional \(m/5\) estimate through the open band. The graph easily satisfies the original inequality. This separates the real loss of that particular proof strategy from a counterexample to the target. The finite measure on its 1,260 pentagons is included in the replay.

## Archive search and inheritance

The search used revision `bae228bb43` as a fixed historical corpus, seed 230053, and twelve vocabularies spanning Fourier analysis, codes, convex geometry, statistical mechanics, networks, finite geometry, topology, additive number theory, representations, matroids, dynamics and mathematical physics. The program shuffled the corpus, screened the text of 3,346 reflections, 1,627 session-directory representatives and 1,988 other result notes, and retained three excerpts per field for inspection. All 6,961 files were screened; the fields overlap. Keyword matches propose leads, and each theorem above has its own proof or finite certificate. [Archive search replay](archive_survey.py)

The archived Nemenyi repair calculation tracks a Hamming cost on a whole set of compatible choices. On this problem the corresponding object is a measure on actual cuts, since inconsistent edge-by-edge choices cannot define a coloring. The sorted-prefix decomposition in the earlier tournament session supplies the positive coefficients for the Petersen inequality. Earlier signed Lonely Runner calculations supply the identity between binary switching and the cut coset. The double-cover and Collatz materials supplied transport questions, but no graph homomorphism or cut inequality from them alone. [Nemenyi repair](../nemenyi_common_arc_repairs_20261128/README.md) · [Ordered-weight decomposition](../session192_surprising_approaches_20261105/weighted_cuts/PROOF.md) · [THM-429, signed-pairwise floor as MaxCut](../../../01-canon/theorems/THM-429-signed-pairwise-floor-is-a-maxcut-LRC.md)

Concurrent work clarifies the use of the cut certificates. The corrected five-class satellite proof budgets a shared class only once. The binary-palette proof covers templates with at most four independent generator relations, and its square-sum example demonstrates why retaining the repeated square label 16 can lose the pentagon. A follow-up embeds the 32-site square-sum graph after its unique triangle has been repaired into a 32-state Fano template. This explicitly connects the old edge labels to a cut bound for arbitrary blow-ups. A global cut for a uniform Cayley graph in the present packet need not control each generator for a nonuniform blow-up. The pointwise cut banks, quantitative Petersen deficit and pinned-block costs supply three different ways to check that step. [Corrected shared-class proof](../conjectures_io_pentagon_satellites_totient_support_20261130/SHARED_CLASSES.md) · [Binary cut certificates](../erdos23_binary_cut_fano_certificates_20261130/README.md) · [Square-sum examples](../erdos23_binary_cut_fano_certificates_20261130/BRIDGES.md) · [Repaired 32-site construction](../square_sum_25_32_fano_cut_bridge_20261130/README.md)

## What remains open

For a maximum cut with crossing graph \(B\) and uncut edges \(M\), triangle-freeness gives \(25\beta\le\sum_{uv\in M}(d_B(u,v)+1)^2\). An upper bound of \(N^2\) on this sum for one optimum per connected graph would prove the conjecture. The two-terminal theorem allows several bad edges with different detour lengths. It relies on independent path interiors after the terminal colors are fixed. Controlling the same vertex mass when several detours overlap in different internal vertices remains open. In the finite census all equality graphs for this stronger quantity are balanced blow-ups of odd cycles, including cycles longer than five. A proof which forces every tight detour configuration to be pentagonal already fails at \(C_7\). [Ferudun, §7](https://arxiv.org/html/2606.28041v1#S7) · [Proofs and finite boundary](NETWORK.md)

## Reproduction

Run from this directory with Python, NumPy, NetworkX, a C++17 compiler and nauty's `geng`.

```sh
python3 archive_survey.py
python3 petersen.py
python3 metric_cuts.py
python3 packing.py
python3 theta.py
c++ -O3 -std=c++17 gamma_scan.cpp -o /tmp/erdos23_gamma
for n in 5 6 7 8 9 10 11 12; do
    geng -q -ct "$n" | /tmp/erdos23_gamma "$n" || exit 1
done
```

The Petersen check covers all 30,240 orderings up to the ground-set symmetry. The census covers 1,246,466 graphs and 2,863,415 maximum cuts modulo global reversal. The spectral, packing and theta scripts exercise both the positive identities and the examples that delimit them.
