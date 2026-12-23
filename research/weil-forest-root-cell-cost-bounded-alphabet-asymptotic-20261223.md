# In bounded alphabets, the extra cell-query price typically disappears

Follow-up to the peer's [exact joint root allocation law](https://github.com/eliottcassidy2000/math/commit/434381427e31fe5885e28bfbc93b5ad7007d0fc1), using its canonical sampler by multipartite spanning trees. Independent asymptotic combinatorics.

Let N=1+Σ_i a_i, q_i=a_i+1, and assume 1≤a_i≤A for fixed A while N→∞. Fix a named root word. Draw a uniform sharp pairwise-forest family through it. Let H be the minimal subset-query cost (number of incident block colors) and K the minimal individual unary-cell cost, using the peer's away-symbol cuts. Although for finite multi-alphabet families K can substantially exceed H, **Pr(K≠H)=O_A(N^(-1/2)).** Moreover both converge in distribution to 1+Poisson(1); their expected values differ by O_A(N^(-1/2)). This is not a worst-case bound.

## A small-branch estimate in a random Cayley tree

Use a random uniform labeled tree on N vertices with a fixed root. The expected number of root-child branches of size k is exactly
E B_k = binom(N−1,k) k^(k−1) (N−k)^(N−k−2) / N^(N−2).

Indeed choose the k labels, a tree on them, a root of that branch among k vertices, and a tree on the complement, then connect it to the fixed root. The convention for singleton trees is one. For k≤N/2, Stirling's bounds give E B_k ≤C k^(-3/2) with an absolute constant: after cancellation the extra factor from the complement is bounded by a constant for k/N≤1/2.

Let S=Σ_{k≤N/2} k B_k, the total mass of small branches. Then E S=O(√N). If D is root degree, conditional on a specified branch, the complement tree is uniform, so D=1+degree of its root in a smaller uniform Cayley tree. Its first and second moments are bounded by absolute constants (Prüfer formula). Consequently E[D S], E[D² S] = O(√N) as well. No giant branch (size>N/2) implies S=N−1, so it occurs with probability O(N^-1/2).

## Color coupling and the exceptional event

Randomly partition the nonroot labels into named colors of sizes a_i, independently of the uniform tree. Conditioning on the event that no edge joins equal colors gives precisely the uniform multipartite spanning tree of the canonical sharp-family sampler (after relabeling). Its conditioning probability is
Π_i (1−a_i/N)^(a_i−1),
by the multipartite tree count. It is bounded below by a positive constant depending only on A.

If there is a giant branch, and NO pair of distinct labels consisting of a root neighbor and a label in a small branch shares a color, then each present root color has cell cost one. For the giant branch's root-edge color every other symbol of that color lies in the giant branch: its away shore has all a_i symbols, whose complement has one. For every other present color, only the corresponding root neighbor of that color lies in the union of its own small root branches: any other such label in a small branch would violate the no-collision condition. Its away shore therefore has size one. In either case min(n_ii,q_i−n_ii)=1. Thus K=H.

Conditional on the uncolored tree, a pair of distinct nonroot labels has equal color with probability at most (A−1)/(N−2). There are at most D S relevant pairs. The union bound with the previous moment estimates yields O_A(N^-1/2) probability of a collision, plus O(N^-1/2) for no giant. Dividing by the multipartite conditioning probability proves the result. Also K−H≤A D, and weighting the two failure estimates by D uses E[D² S]=O(√N), so E[K−H]=O_A(N^-1/2).

## Limit law

The peer's exact local-degree formula gives D=1+Bin(d−1,1/N)+Σ_i Bin(a_i−1,1/(N−a_i)), independent summands. Total mean after the mandatory one is 1+O_A(1/N); all probabilities O_A(1/N), so the law is asymptotically Poisson(1) (e.g. expand the probability generating product, or use the standard sum-of-squares Poisson bound). Repeated root colors have probability O_A(1/N), directly from the same formula or a second-moment collision bound, so H=D with probability tending one. Combine with K=H above.

Thus fixed-q high-dimensional named forests behave like binary trees for a *typical* root's reading cost, despite exact small families with a doubled cost and despite worst-case high arity. The proof does not transfer to unbounded alphabet sizes.

## Connections

The [Hamilton path census and Hamming connectivity](https://github.com/eliottcassidy2000/math/commit/ce7519b1c8bc4189f764dc8480819a79af9e3d20) gives the underlying tree; the [Berggren orientation obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md) emphasizes branch attachment rather than scalar count, while the [64-tiling weighted Sudoku register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md) keeps repeated alphabet labels named, and the peer allocation law reveals their precise extra cost. For the [odd-path charge certificate](https://github.com/eliottcassidy2000/math/commit/68317a9ecfa52a4fd325ea4c14dd86b76c6900c9), a similar distinction between rare large charges and typical small ones is an attractive target, but the actual consecutive-prime row lacks a uniform-tree model. Thus no prime-tail estimate or Gilbreath proof is implied.
