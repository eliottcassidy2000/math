# Two saved XOR reads require a radical, not just zero acceptance parity

The [cyclic-window decision tree](https://github.com/eliottcassidy2000/math/blob/8b33c051affa6f11ef522ff6b12d4082483a0ab9/research/gilbreath-all-circular-window-adaptive-parity-sharp.md) maintains even acceptance cardinality down to one free bit. That always saves a read whenever the full Boolean degree is absent. Saving *two* reads is different.

Let F on F₂^n have Boolean degree at most n−2, with n≥3. All raw moments of acceptance through degree one then vanish in F₂: Σ_x F(x)=Σ_x F(x)x_i=0, by multilinear summation. Define the alternating matrix Q with entries Σ_x F(x)x_i x_j. Its diagonal vanishes by the first moments. These off-diagonal entries are exactly the degree-(n−2) coefficients on the complementary supports: the top coefficient and coefficients missing just one coordinate are zero.

If the first query is a·x=t and b is any ambient mask, then the moment of b on that branch is
[
 \sum_{x:a\cdot x=t}F(x)(b\cdot x)=a^T Q b.
]
The identity follows from the affine fiber indicator 1+t+a·x. The branch already has even acceptance count. Hence **both first-query branches have degree ≤n−3 in their n−1 free coordinates iff a lies in the radical of Q**. Indeed, ambient linear functions restrict to all branch linear functions up to a constant, and the zero constant moment means that the choice of origin does not matter.

This condition is necessary for a depth-(n−2) adaptive XOR tree: each branch would have only n−3 queries left. In particular if Q is nonsingular, the adaptive cost is exactly n−1. For the upper bound, on an even branch choose a nonzero mask orthogonal to the bitwise sum of its accepted assignments whenever there are at least two free bits. Both answers remain even; at one free bit the function is constant. Thus the degree lower bound can fail to be exact already one layer below the cyclic-window exception.

Example on four free bits: F=x₁x₂+x₃x₄ has degree two, yet costs exactly three reads. The moment matrix has precisely the two complementary off-diagonal pairs, and is nonsingular. This parallels the four-vertex XOR tile: two disjoint pair effects can cancel in the reported bit while both pair marks remain visible to a second comparison. More generally for every even n≥4, partition coordinates into duads and take the sum of the degree-(n−2) monomials omitting one duad at a time. The moment matrix is the adjacency matrix of the duad matching and gives the same exact one-read saving.

A nonzero radical only guarantees that the first split has the required degree; applying the test recursively is needed for deeper savings. No constraint on actual prime-gap heights follows.
