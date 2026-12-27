# Exact symmetry counts after one or two random arcs are added to a planted directed path

Plant 1→2→...→n. Choose K residual unordered pairs uniformly without replacement from the N₀=binom(n,2)−(n−1) nonpath pairs and orient each independently and fairly. For n≥4:
```
K=1:  P(nonrigid) = 1/(2N₀).
K=2:  P(nonrigid) = [3 floor((n−1)/2)−2]/[4 binom(N₀,2)] ∼ 3/n³.
```
With one extra arc the only nonrigid result is the directed cycle. With two, the nonrigid instances instead have order-two automorphism groups. Separately, the proof below gives an elementary O(1/n) bound whenever 2K/n≤c<2, without using the full orbit-penalty estimate of the discussion.

## Common arcs and the closing edge

For any automorphism π, write P for the planted directed path, b=|πP minus P|, and U=P∪πP. A nonidentity permutation has b≥1. The word π(1),...,π(n) consists of b+1 maximal increasing runs of consecutive values. Their value blocks are intervals in [1,n], and this description gives at most binom(n−1,b)(b+1)!≤(b+1)n^b candidates.

If U is invariant under π and does not contain n→1, its common edges P∩πP are exactly those arcs in U whose tail has outdegree one and whose head has indegree one in U. Common edges clearly have that property. An arc only in P could do so only if it is π(n)→π(1); invariance would then imply n→1 in U. An arc only in πP could do so only if it is n→1 itself. Thus any such π permutes the named directed run components of the common edges, preserving their lengths, with isolated vertices counted as length-one runs.

## Exact fixed-extra counts

For K=1 we must have b=1, and the only nontrivial ordering of two increasing value runs is their rotation. Its new arc is precisely the closing edge n→1. With K=2 and that edge present, the full directed cycle is the unique Hamilton cycle of the board: using the single other chord cannot preserve the unique incoming edge requirement at the skipped successor of that chord's tail. Hence an automorphism would have to rotate the directed cycle and fix the chord's tail and head, which forces the identity.

For K=2 without closure the only possibility is b=2. Now U is the full board and is invariant. Write A,B,C for the three consecutive value blocks. To give two breaks, the image order can only be A,C,B; B,A,C; or C,B,A. By the intrinsic-run argument these are equal-length block swaps. The first two require that the swapped adjacent blocks have common length at least two (swapping two adjacent singletons reverses a planted arc); each gives floor((n−1)/2)−1 choices. The third swaps the exterior blocks, and permits every common length from 1 to floor((n−1)/2). Its nonswapped middle is nonempty. At n≥4 the resulting two chords are legal in every listed case. Conversely the equal-length swap preserves the board, carrying the original boundary arcs to the added ones and conversely. The intrinsic runs recover the same three blocks from the board; the two new directed arcs recover their image order. Therefore no two counted cases coincide, and there is only one nonidentity symmetry per board.

Here is the direct check by enumerating both added unordered pairs and their four orientations, trying all directed Hamilton paths as potential images of the planted one. Results (n, boards, nonrigid):
```
(4,12,1), (5,60,4), (6,180,4), (7,420,7), (8,840,7),
(9,1512,10), (10,2520,10), (11,3960,13), (12,5940,13).
```

## A direct constant-degree bound without an orbit penalty

When 2K/n≤c<2, one has r_n=nK/(2N₀)≤r<1 for all sufficiently large n. The probability of any f prescribed new oriented arcs is at most (r_n/n)^f by the exact hypergeometric ratio. Incompatible arc requests have probability zero. The closing edge contributes O(1/n). For a candidate with b breaks where πU is not contained in U, an automorphism needs at least one further new oriented arc besides those b. Summing the (b+1)n^b count times the bound for b+1 arcs gives O(1/n).

It remains to count candidates for which U is invariant and the closing edge is absent. The common runs must have a repeated length, since otherwise π would fix every directed run and every vertex. In a uniform positive composition of n into L=b+1 parts, two specified parts are equal with probability at most (L−1)/(n−1). Indeed given their total s the probability is at most 1/(s−1), whose expectation is (L−1)/(n−1) by summing the composition counts (also true for L=2). The union bound over pairs of parts reduces the candidate count by a factor O((b+1)^3/n). Multiplying by the probability bound for b required arcs and summing over b proves O(1/n), uniformly for any fixed c<2. This simple proof's range is narrower than the full constant-degree orbit-penalty argument; the exact K=2 result is a finer fixed-extra comparison.
