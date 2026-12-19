# Universal parity repair of five-faces has a linear lower bound

[Paley's pentad repair](https://github.com/eliottcassidy2000/math/blob/f85785ed4d5ec356079e8bb0e99839832a6aa113/research/coordinate-five-face-mark-obstruction-and-parity-repair.md) chooses extra shared parity rows for a named finite family. Consider instead a single linear parity bank that must repair **every** bad pentad in the entire d-dimensional binary cube, without changing its old labels. For d≥4 its exact feasibility condition is a disjoint-block test:

> Let c_j∈F₂^k be the k-vector of parity coefficients at coordinate j. For every four disjoint nonempty blocks A₁,…,A₄ of coordinates, at least two of the four sums ⊕_(j∈A_i)c_j must have a common nonzero coordinate.

In particular, such a bank needs k≥floor((d−1)/3); an arbitrary full rank of its parity matrix alone does not certify the test. The statement is about binary **linear parity rows**, not arbitrary new bit functions or quadratic moments.

## Why disjoint blocks are exact

Complement at the bad pentad's anchor. Each of the d original bit rows is zero or one of the four weight-three words; group equal nonzero types into four disjoint blocks A_i. All blocks are nonempty by affine independence mod 2. Conversely any such four blocks realize a bad pentad: take anchor zero, and take its four complements to have bit 1 on each of the other three blocks and zero elsewhere. Their bit matrix contains J₄−I₄, which is invertible mod 2 and singular mod 3.

For a parity row let t be its four block-sum bits. Its four recentered new entries are y=t+(sum t_i)·(1,1,1,1), in binary arithmetic. The failing y have weight 0 or 3. Under that involution, precisely the t of weight 0 or 1 fail. Thus an added row succeeds iff its bit is present in at least two of the block sums. A successful row supplies a unit minor, not just full rank at each prime.

## Lower and upper scales

If d≥3(k+1)+1, choose three disjoint pools with k+1 coordinates and reserve at least one coordinate outside them. Each pool has a nonempty zero-sum subset because k+1 columns of F₂^k are linearly dependent. Use those three zero-sum subsets and the reserved singleton as the four blocks. All k rows fail simultaneously, proving the lower bound.

For comparison, there are at most 5^d/24 unordered partitions into the four nonempty blocks and an unused block. Each fixed collection fails on a random parity row with probability 5/16, independent across rows. Hence the general upper bound is the smallest k satisfying (5^d/24)(5/16)^k<1. This is O(d), matching the order of the lower bound; the constants remain open. The disjoint zero pools show why an argument based only on a few named pentads cannot achieve a sublinear bank for the full cube.

Structural link: the [marked coverage wheel](https://github.com/eliottcassidy2000/math/blob/5f2e51814eb1ff06da8e32176fc2b08a3892dd7e/research/hardy-chan-pak-357-sharp-joint-avoidance-all-depths.md) likewise distinguishes per-bin feasibility from the ability to fill a whole pattern. Here the bottleneck is three disjoint linear dependencies, not prime divisibility.
