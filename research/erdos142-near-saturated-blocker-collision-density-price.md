# Sparse label support forbids dense actual Erdős 142 blocker rectangles

Companion to [odd-lane sharpness](https://github.com/eliottcassidy2000/math/commit/20de36ce453ddded1bf6c4ad0ad1add8f983d937) and [weighted/saturated density audit](https://github.com/eliottcassidy2000/each-problem/commit/e54160f7eada5c2b07a0e83004f5ff1f898446b8). **Proved** quantitative collision inequality and a stronger asymptotic vanishing-density conclusion via Solymosi's dense restricted-sumset theorem. These are genuine physical-board constraints, not a near-extremizer existence statement.

Let P,Q be earlier/later subsets of the old 3-AP-free board, with every p<q, sizes m,n. Let B be the new 3-AP-free batch. On the rectangle use an edge (p,q) iff 2q−p belongs to B. Let E be edge count, D=mn−E missing count, L the number of distinct labels on edges.

## Finite collision tariff, exact for complete rectangles

For any two distinct cells with the same label b,
    2q−p = 2q'−p'=b.
Both coordinates differ. Their two crossed labels are b±2(q'−q), forming a nondegenerate 3-AP with b. Thus at least one of the two crossed cells is missing. Charge each pair of same-label cells to one such missing cell. Any fixed missing cell (p,q') can receive at most min(m−1,n−1) charges: choose q≠q', then p'=p+2(q'−q) is uniquely determined in P, and the map between choices is injective. Therefore if a_b counts the cells of label b,
    (E²/L−E)/2 <= sum_b binom(a_b,2) <= D min(m−1,n−1).
Equivalently,
    L >= E² / (E+2D min(m−1,n−1)).
At D=0 it forces all labels distinct, recovering the exact saturated rectangle result. For equal-sized lanes k,k and missing fraction epsilon, it reads
    L >= (1−epsilon)² k²/[1−epsilon+2epsilon(k−1)].
Thus the roughly quadratic cost persists for epsilon=O(1/k), and in a near-saturated family with epsilon→0 it forces L/k→infinity. This is a literal count, not an independence estimate. When only the batch interval length is known, substitute L<=r3(length) to lower bound the missing fraction.

## Any fixed positive edge density also needs superlinear label support

For every fixed density delta>0 and fixed K>0, for all sufficiently large k there is NO such rectangle with |P|=|Q|=k, E>=delta k² and L<=K k. In fact this conclusion does not even require B itself to be 3-AP-free (the old sides must be).

Proof: take the set A*=(-P) union (2Q+T), with integer T chosen so these two blocks are far enough apart that a 3-term AP cannot cross the gap. For example take all absolute values of -P and 2Q <=R and T>6R; then a triple with two points in one block and the other in the other has unequal adjacent gaps. Each block separately is 3-AP-free, so A* is 3-AP-free and has 2k distinct sites. Put a bipartite graph on A* using precisely the original edge cells. Its restricted sumset is the L labels shifted by T, since -p+(2q+T)=T+(2q−p).

Apply [J. Solymosi, Arithmetic Progressions in Sets with Small Sumsets (2006), Theorem 1.1 for length 3](https://personal.math.ubc.ca/~solymosi/sajatcikkek/apcpc.pdf): a sufficiently large integer set with quadratically many graph edges and a restricted sumset of bounded linear size contains a nontrivial 3-AP. Here the graph has at least (delta/4)|A*|² edges and restricted sumset at most (K/2)|A*|, contradicting the construction. This proves the stated uniform cutoff depending only on delta and K, independent of the original coordinates, residue labels, or shell height. The theorem's threshold is not evaluated numerically here.

Hence along any sequence of balanced growing rectangles of actual old sites, if the used new-label support is O(k), edge density must be o(1), not merely bounded away from one. This is a global additive-combinatorial price complementary to the explicit finite collision tariff. In the actual batch problem it constrains a saturated-lane construction with only linearly many new sites; it does not alone bound all possible weighted LP integrality gaps (a sparse graph can have an odd-cycle gap), nor show a cheap batch or settle either signed mean.

Archive bridges: the [thin dyadic-core decoder](https://github.com/eliottcassidy2000/math/commit/b963a6c9339503c252de3b26661b22330b27de5c) keeps named edge obligations; [filtered Mondrian contacts](https://github.com/eliottcassidy2000/math/commit/4c942afd9ed5833f5ced034c7524e7048f5bb862) distinguishes each rectangle overlap; the [additive-energy dichotomy](https://github.com/eliottcassidy2000/math/commit/7c06fd1a1144e4a7684dc929c61b3e7eb4dfcb31) separates actual high-energy additive structure from just a coarse density. No solution of Erdős 142 is claimed.
