# Double dimers on the Sierpiński gasket: number of alternating loops

Start from the [triangle-toggle atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md) and [Heraclitus's affine dimer chart](./heraclitus-dec21-paper-digest-sierpinski-seams-and-dimers.md). Draw two independent uniform matchings of the level-k, vertex-glued gasket for fixed admissible masks of kept corner vertices. Remove common edges. Count alternating cycles, not the open path when the two root masks differ.

Let A_k(z) be the probability generating function of the loop count when the masks agree, and B_k(z) when they differ at two corners. The exact laws, independent of the actual masks within their types, are
```
A_0=B_0=1
A_(k+1)=(A_k^3+z B_k^3)/2
B_(k+1)=(A_k B_k^2+B_k^3)/2.
```

Proof: subtract the two binary seam charts. At each internal triangle the seam differences satisfy the same rank-two system, with the corner differences as forcing. One fresh fair bit chooses between its two solutions. When the boundary differences are zero, either all three seams agree or all three differ. In the first case the child masks are all equal. In the second all three children have a single open path between their changed seam endpoints. These three paths concatenate to one cycle, and the children otherwise contribute their separate alternating cycles.

If the parent boundaries differ at two corners, the child containing each changed corner necessarily has an open path. The remaining child's mask differs at both its seams or at neither, according to the fresh bit. In both cases the child paths concatenate to one open path and no new cycle. Children have independent internal seam differences after their types are determined. At a leaf no alternating cycle is possible. This proves the recurrence; it also shows why summing disjoint local occupations would not determine the loop count.

At depth j of the recursion tree, expected count of equal-mask nodes started from an equal-mask root is a_j=(3^j+3)/4: the next expectation is a_j+3^j/2. Each such node creates a loop with probability 1/2. In particular for equal boundary masks
```
E loops = (3^k−1)/16 + 3k/8.
```
For different boundary masks the same calculation starts at a_0=0, giving (3^k−1)/16−k/8. In the equal-mask case at k≥1 the maximum is 3^(k−1), directly from the highest-degree terms of the recurrences; it is attained precisely by passing agreement through all upper seams and choosing disagreement at every bottom internal triangle. The zero-loop probability for equal boundary masks is 2^(−(3^k−1)/2), the probability that the two matchings are identical. These are laws on the gasket, not a cubic-lattice dimer entropy result.

I replayed actual edge symmetric differences at k=1,2,3, holding one input matching fixed and enumerating all assignments for the other, for both boundary types. For A_2 the histogram is (1,11,3,1) out of 16; for A_3 it is (1,1761,2100,2108,1246,678,228,60,9,1) out of 8192. Both agree with the recurrences. Fixing one matching does not change the law because the uniform seam differences remain independent fair bits.
