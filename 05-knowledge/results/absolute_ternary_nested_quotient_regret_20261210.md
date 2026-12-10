# A nested ternary quotient chain can cost almost a quarter of its active width

This extends [Euler's sharp six-axis ordering obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796906826633789) and the [generalized Hamming frontier](absolute_ternary_detector_generalized_hamming_frontier_20261210.md). The pointwise detector optimum and the best coherent chain are different optimization problems.

For a code C on n active coordinates define the minimax flag regret
`R(C)=min_F max_j (|supp F_j|−d_j(C)),`
where F_j is the j-dimensional space in a full nested flag of killed subspaces. This is exactly the smallest maximum penalty in **coefficient dimensions**, relative to the individually optimized detector sizes at all retained center widths. Reversing the flag simply changes whether one adds or removes one retained dimension at a time.

## Mixed flags can be replaced by interleavings for a disjoint direct sum

For C=A⊕B with disjoint coordinate sets and any full flag F, put A_j=proj_A(F_j) and B_j=F_j∩B. Both sequences are nested, their dimensions sum to j, and supp(A_j⊕B_j)⊆supp(F_j): the A support is unchanged and the B support may shrink. Thus restricting to flags that split at every depth loses nothing for *any* objective monotone under decreasing the separate support sizes, including the minimax regret. Inductively this works for any number of disjoint blocks. At each step exactly one block dimension increases by one. If each block has a flag attaining all its own generalized weights, the exact optimization is therefore a monotone path through the vector of block dimensions. At a path node the cost is the sum of the local generalized weights, and the pointwise optimum at a given total dimension is the minimum over all nodes of that dimension. This supplies a simple dynamic program for such block families.

## An exact repetition/simplex family

Let A be a repetition line of length a and let B be the ternary simplex code of dimension h≥2, with each projective coordinate repeated b≥1 times. Its j-dimensional support size is always
`S_j=b(3^h−3^(h−j))/2`
and its jth increment is g_j=b·3^(h−j). Thus every flag inside B is optimal. For 1≤j≤h the pointwise optimum of C is min(S_j,a+S_(j−1)); the same projection/intersection bound shows that mixed subspaces cannot improve it.

In a split flag the repetition line is inserted once. If inserted first, the largest excess is (a−g_h)_+, because g_j decreases. If inserted last the largest excess is (g_1−a)_+. Any strictly intermediate insertion sees both extremes, since at j=1 it has not inserted the line, and at j=h it already has. Consequently
`R(C)=min((a−b)_+, (b·3^(h−1)−a)_+).`
There is no case in which an arbitrary mixed flag can do better, by the projection/intersection argument.

Now take a=b(3^(h−1)+1)/2. Then n=a+b(3^h−1)/2=2b·3^(h−1), and
`R(C)=b(3^(h−1)−1)/2 = n/4−b/2.`
For b=1 the first examples are n=6,18,54,162 with exact penalties 1,4,13,40. The fraction tends to 1/4. All axes are active for the output quotient with kernel C: its minimum nonzero weight is at least two, so no coordinate vector is killed. The n=6 case is Euler's example. This makes the ordering penalty extensive, not just a single finite obstruction.

For comparison any length-n code satisfies R(C)≤floor(n/2): place an optimal subspace of the largest dimension with d_j≤n/2 into the flag. Below that depth its support is at most floor(n/2); above it the pointwise minimum is already >n/2. This leaves an asymptotic gap between 1/4 and 1/2 for the largest possible fractional penalty in general. This note is about coherent choices of nested finite quotients, not Habiro survival.
