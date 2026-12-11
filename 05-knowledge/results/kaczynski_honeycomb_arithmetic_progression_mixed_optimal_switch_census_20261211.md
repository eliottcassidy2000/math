# The arithmetic-progression honeycomb has an exact mixed optimal-switch census

The [one-sided domino law](kaczynski_honeycomb_all_cover_flip_budget_and_domino_faces_20261211.md) counts switches in only one cubic part. Here both types of junction may be switched. For the cyclic offset triple {−1,0,1} on F≥3 columns, the numbers of **labelled minimum-size cellular switches** are
```
F=2k+1:     (2k+1)·2^k
F=2k:       (3k²+2k)·2^(k−1).
```
The counts do not quotient rotations or exchange the two junction classes. Assume a saturated physical honeycomb with each chain of length at least two.

In the skeleton, A_i is joined to B_(i−1), B_i and B_(i+1). View each column as a vertical rung and each adjacent pair of columns as a pair of crossing links. The columns with both vertices surviving are I, those with one surviving are S, and those with none surviving are D. If X is the flipped set, let e(X) count skeleton edges whose two endpoints are flipped. The number of components of a nonempty residual forest is 2|X|−F−e(X), by counting deleted edges. Forestness of the residual skeleton is equivalent to physical forestness: two flipped endpoints leave the interiors of that chain as a separate path, never a cycle. Hadamard's radial argument then gives cellularity.

Two adjacent I columns give a four-cycle and are forbidden. Contract the surviving I rungs in every other configuration. An I-S adjacency always contributes exactly one residual link. An S-S adjacency contributes one residual link exactly when it contributes one flipped-flipped link, because the two rails are a perfect matching between the two columns. A D column cuts the residual graph there completely.

## Odd: one missing link

At F=2k+1 the sharp minimum |X|=k+1 forces e(X)=0, so there is no D. The k I columns separate the k+1 S columns except for one S-S adjacency. Choose that edge in F ways. At the seam, exactly two of the four possible label assignments make its link absent. The other k−1 S labels are free. The contraction is a path through every column, so all these choices work.

## Even: two gaps, or a single isolated physical chain

At F=2k the minimum |X|=k+1 allows e(X)=0 or 1.

* **No D.** There are k−1 I's and k+1 S's, with precisely two S-S adjacencies. Counting circular placements of the nonadjacent I's gives (F/(k+1)\binom{k+1}{k-1}=k²). The two S-S comparisons are independent constraints on the binary labels (the two marked edges form a forest on the S columns), so each prescribed presence pattern has (2^{k-1}) preimages. The residual graph is acyclic exactly when at least one of the two links is absent. Both absent gives (k²2^{k-1}) choices; exactly one absent gives (2k²2^{k-1}).
* **One D.** Its flipped rung already uses the entire allowance e(X)=1. Both neighboring columns must be I, since an S there would create another flipped-flipped link. The only possible pattern is the alternating path I-S-⋯-S-I after removing the D: there are k I's and k−1 S's. Choose D in F ways and assign all S labels freely. The path is a tree. Two D's are impossible since their rungs would already give e(X)≥2.

Thus exactly (k²2^{k-1}) even optima leave two skeleton trees. With a marked missing seam, the I-count t of the next tree is uniform on 0,…,k−1: pick the marked edge and t to determine the alternating placement, then the label assignment count is constant. That tree has (3t+1) surviving skeleton vertices. For common chain length ℓ, its physical vertex count is (u+(ℓ−1)(2u+1)), with (u=3t+1): the number of chains incident to the component is ((u−1)+(u+2)). Its face then has boundary length twice that vertex count plus four. The other ((2k²+2k)2^{k-1}) optima leave one skeleton tree **and** a separate path inside the unique doubly flipped chain. If that chain has length ℓ_e, the latter physical face has boundary length (2ℓ_e+2). This is why the topology still gives two disk faces even when the skeleton retains only one tree.

An exhaustive residual-union–find check over all flip subsets of the sharp size for F=3 through 12 gives the pairs (e=0,e=1) [[6,0],[8,24],[20,0],[36,96],[56,0],[128,320],[144,0],[400,960],[352,0],[1152,2688]]. The proof uses the two local label comparisons, not an extrapolation of these counts.
