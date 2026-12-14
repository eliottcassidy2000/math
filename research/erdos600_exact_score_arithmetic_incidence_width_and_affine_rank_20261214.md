# Exact score has arithmetic width as well as geometric width

The [few-size decoder](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md), and [the clique lower bound in the number of physical sizes](https://github.com/eliottcassidy2000/math/blob/7039b86afdf0d62f218f859f4cc7305c4f51d580/research/erdos600_exact_score_clique_k_sizes_shared_top_moment_20261214.md), do not make the alphabet size a necessary cost for every instance. There are two exact alternatives for counting and sampling a remote score: rank of the actual neighbor-count matrix modulo balance, and the width of a combined radix-incidence graph. These keep the arithmetic constraints visible rather than requiring one simultaneous global register per fiber size.

## 1. Count affine rank, not the number of available sizes

Let M be the t-by-n neighbor-count matrix, whose column for v records the numbers of original neighbors of each fiber size. Put M′=M−a·1ᵀ for a single reference column a. For every balanced sign vector x, Mx=M′x. Choose a rational row basis of M′ made of actual rows; let its rank be r and call the selected matrix R. The basis coordinates Rx have integer entries of absolute value O(n times the base order), even for partial assignments. The other t−r coordinates are exact rational linear combinations of these, recoverable at the root by Gaussian elimination; the linear-combination coefficients have polynomial encoding length. The ordinary suppressed-core DP therefore keeps r arithmetic registers, the balance, and the quadratic edge count, rather than t registers. Given core width w, its exact complexity is 3^O(w) n_base^O(r+1) poly(bit length). At the root evaluate the rational reconstruction times the actual binary size labels; the total is an integer on attainable states. Backtracking by counts samples exactly as in the original decoder.

This can make a genuine difference in an actual lift. Start with a complete bipartite eligible graph with one private size-one page vertex completing each edge. Give every left vertex the same size and the right vertices distinct sizes. The neighbor-count columns have just two different values, one for each shore, so the affine rank is at most one no matter how many sizes occur. These are marked profiles, not recomputed degrees of a compressed graph.

## 2. Put the carries on a path and the nonzero digit reads on edges

Let d_v be actual weighted degrees computed in binary, T the prescribed score, and H the eligible graph on n sites. Write d_v=Σ_i a_iv 2^i with a_iv∈{0,1}. Take enough digit positions for every d_v and for |T|+n². Build an *arithmetic incidence graph* J:
- include the sign vertices and their eligible edges from H;
- include a vertex for each digit position, joining consecutive digit vertices in a path;
- connect digit i to v exactly when a_iv=1.

Given a width-w decomposition of J, exact counting and uniform sampling are possible in n^O(w+1) times a polynomial in input bit length and decomposition size. In particular the exponent can be constant even when t is unbounded and scores are exponentially large.

To verify the algorithm, guess the quadratic edge-product sum q in [−n²,n²] and require that value at the root as an ordinary integer register. Represent T−q by signed binary digits τ_i: use usual digits if nonnegative, and negate the digits of its absolute value otherwise. Let A_i=Σ_v a_iv x_v. The exact arithmetic condition is equivalent to the unique carry equations

    c_0=0,       A_i+c_i−τ_i=2c_(i+1),       c_after_last=0.

Necessity follows by successively reducing the score difference modulo two and dividing; sufficiency telescopes. Inductively |c_i|≤n+1, since |A_i|≤n and |τ_i|≤1. No integer proportional to the numerical score is ever a table index.

A live sign vertex carries a ternary sign. A live digit vertex carries its incoming and outgoing carries and the partial sum of its introduced sign incidences. A digit-path edge checks equality of the shared carry. On forgetting a digit its incident contributions are complete: check its carry equation. On each eligible edge pay x_u x_v once into the global q register, and keep the usual balance. Joins add partial sums and forgotten totals and identify the named signs and carries. The bag alphabet at each digit has polynomial size in n; all other registers are polynomial too. Each original assignment fixes one q and has a unique carry sequence. Thus there is no multiplicity from the guessed carries, and count-proportional backtracking gives exact sampling.

For a literal high-radix representation with row coefficients smaller than half the radix in every feasible signed sum, use the balanced digits of the target (after the quadratic guess). The row tests have no carry, and one can omit the digit-path edges. The carry-path formulation above works without any such separation.

## An unbounded-alphabet example of bounded arithmetic width

Use disjoint base triangles of sizes (2^(2i),2^(2i+1),1) for i=1,...,m. The two movable sites in each triangle form one eligible edge, and their degree reads are 2^(2i+1)+1 and 2^(2i)+1. Thus all original sizes are distinct except the pages, but the arithmetic incidence graph has width at most four: for each triangle use a bag containing digit zero, its two consecutive high-digit positions, and its two signs. Between these bags, connect the digit path with bags containing zero and the consecutive path endpoints; handle any initial or terminal extra digits by the same small bags. This is an actual compact lift whose exact score can be counted in polynomial time for arbitrary target despite its growing alphabet.

The two decoders do not contradict the hardness reduction: that construction's small set of logically global constraints can still create a wide arithmetic incidence graph or many independent profile rows. Its physical alphabet bound and these arithmetic width bounds measure different resources. This is not a result on the unrestricted Erdős #600 gap.
