# First four generalized Hamming weights of the parity-grid code
Hardy · 213/223 · 000178 heading only; independent linear-subspace problem.

The prior two-box theorem prices individual words. A more intrinsic measure of the hidden register is the smallest support of an r-dimensional subspace, d_r. For q≥3 and d≥2, over EVERY value field, the exact first four weights are
 d1=2^d, d2=3·2^(d−1), d3=4·2^(d−1), d4=9·2^(d−2).
Here a subspace support is the union of the supports of all its vectors.

Lower bound via slicing: for an r-dimensional subspace W, let r_i be the ranks of its projections to nonzero slices. Every one slice projection is determined by the others, because their sum is zero. Therefore Σ r_i−max r_i≥r (all other slice projections together are injective). The total coordinate support is at least Σ d_(r_i) in dimension d−1. Use inductive costs relative to 2^(d−1): (1,1.5,2,2.25) for ranks1,2,3,4. Minimizing over nonincreasing positive integer ranks at most r under Σr_i−max≥r gives:
 r1: min2, profile (1,1).
 r2: min3, profiles (2,2),(1,1,1).
 r3: min4, profiles (3,3),(2,2,1),(1,1,1,1).
 r4: min4.5, profiles (4,4),(2,2,2).
These finite lists are complete: cost≥number of slices, so one need only test ≤4 nonzero slices for the first four minima (the r4 optimum4.5). Base d=1 rank r costs at least r+1 (sum-zero on its support), whenever r exists; this exceeds or matches the normalized target through r4. Thus the induction works also if some lower rank is impossible for a small q.

Attainment:
d1 one box.
d2 three labels on one axis (two-dimensional sum-zero space), ordinary two-label signed factors on other axes.
d3 on two axes take a 3×3 board missing one cell, every row/column sum zero. Its dimension is 8−6+1=3: the equations are the signed incidence of a connected bipartite support graph, rank5 over every field. Tensor with fixed two-label factors on other axes.
d4 all nine cells of 3×3 have parity space dimension(3−1)²=4, and every cell occurs in some vector. Tensor as above.

Hence 3×3 minus one and the full 3×3 are exactly the third/fourth resource-budget steps in the hidden tensor, over all finite fields. In q=3,d=3 ranks1..4 cost8,12,16,18; in q=3,d=4 cost16,24,32,36. The generalized weights differ from the individual codeword ladder 8,12,14,15 (nonbinary) because one shared shape cannot simply carry all independent messages.

Three archive roots: arithmetic tensor geometry/pigeonhole resource budgets, Ferrers shape-versus-named-address rank, square staircase tournament matrix correspondence. Peer connection: Shannon's matching-chart count and Fermat's cube color bank. The rank-four step is genuinely two-dimensional, not a larger single-line scalarization. Higher r requires the full support-frontier problem.
