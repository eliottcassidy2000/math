# Detect every width-k cyclic score on rings of size 3k−2

2026-12-11. Improves the universal size bound 4k−2 from the [Rule 30 scalar theorem](euclid_rule30_s268_exact_histogram_horizon_20261211.md). This is a theorem for cyclic observables, not a relation between the finite ring and the folded tower.

Let f be a local real potential of width k>=2, and choose an interior word u of length k−2 for which its mixed endpoint difference D_f(u)=f(0u0)+f(1u1)−f(0u1)−f(1u0) is nonzero. For **every N>=3k−2**, there are two binary rings of size N with identical (k−1)-histograms and cyclic-score difference exactly D_f(u). This gives a universal threshold N>=3(k+2t)−2 for the sharp Rule 30 horizon of a nonconstant reduced starting width k after t steps, whenever the final effective width is at least two.

## Proof

Use the directed binary de Bruijn graph whose vertices are words of length k−1; each k-word labels one directed edge. Start with each of the two periodic words 0u and 1u as a closed walk of length k−1. They include 0u0 and 1u1 respectively, and the two walks are disjoint since their vertex words have different weights. Retain every other edge of both walks. Replacing the two named edges with 0u1 and 1u0 joins the two retained paths into a single closed walk of length 2(k−1). These two edge multigraphs therefore differ by exactly the claimed switch, and have identical in- and out-degrees at every vertex.

To guarantee that the un-switched multigraph is connected while padding both lengths equally, add the same closed walk spelled by the cyclic word 0u1 followed by N−(3k−2) zeros. It touches both cycles at 0u and u1, and it touches the switched walk at those vertices as well. Each edge multigraph is now balanced and connected on its nonempty support. Take an Euler tour in each and read the corresponding circular bit string. The common vertex-degree vector gives equal (k−1)-histograms. The difference in the score is exactly the switch evaluation.

## Finite scout toward the optimal N

At fixed k,N, enumerate binary necklaces, bucket by their (k−1)-histograms, and take within-bucket differences of the k-window counts for words 1u1. This is the full mixed-coordinate space of dimension 2^(k−2), since the three other endpoint choices within each u are determined in a difference by the shared row and column sums. In an exact finite-field rank scout modulo 101, the first N with full rank over that field was 4,6,8,10,13,15 for k=2,...,7. A full rank mod 101 certifies full rational rank; a deficient rank mod 101 alone does not certify rational deficiency. The reproducible all-N construction above does not rely on the scout. The optimal universal size remains open in this note.
