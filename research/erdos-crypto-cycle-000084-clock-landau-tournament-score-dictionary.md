# Clock blocks are Landau score classes: exact tournament dictionary at first interior rung

Cycle 151/223, 000084 title only, independent pure combinatorics. Continue [082](https://github.com/eliottcassidy2000/math/commit/28b0641808665d487ba7d2b3a2f8a1fd456f5aac) and [083](https://github.com/eliottcassidy2000/math/commit/43765ff5e39d76c459882b8834414671ce260f3f). This gives an exact dictionary with the original tournament metagraph, not a shared numerical echo.

**Theorem.** For L=h+1 and r=1, the optimal marked block vertices are in bijection with nondecreasing tournament score sequences on L vertices having a **unique maximum score**. The r=L-1 vertices are dual by the blockwise complement. Arrow compatibility is a triangular erosion of Landau slack. The 3->5 threshold of the clock has a genuine tournament interpretation.

Let k_0,...,k_(L-1) be a marked block, with sum L(h-1)+1 and prefixes bounded by i(h-1+1/L). Put
    a_i=h-1+i-k_i.
Increment constraint k_(i+1)<=k_i+1 says a is nondecreasing. The first a>=0, and the last <=h-1 because k_last>=h; hence all entries range 0..h-1. Total a=binom(L,2)-1. For all prefix lengths i<L, integrality of the block prefix bound makes sum first i a >= binom(i,2). Add one to the last a, obtaining d. Landau's theorem says d is a tournament score sequence; last degree is strictly larger than all others. Conversely subtract one from the last degree of any such sequence. All previous conditions recover the block and its increment/prefix inequalities. This is bijective for all L>=2, with no enumeration assumption.

Landau slack E_i=sum_(j<i)a_j-binom(i,2); E_0=0, E_L=-1 and other E>=0. The centered block prefix is P_i=-E_i-i/L even at endpoint. Substitute into the arrow inequality of 083: P_i<=max_j(Q_j-c_1(j-i)). Fractional parts cancel, giving exactly
    E_i >= min_(0<=j<=L) [E'_j + (j-i)(j-i+1)/2].
This is a directed triangular-kernel erosion on the *entire named slack path*, not just the total score deficit. In particular a source zero cut at 1<=i<=L-2 forces a target zero cut at i or i-1 (including 0), since the kernel is nonnegative and E'_L=-1 cannot reach zero that far from the end. The last cut i=L-1 has the physical endpoint exception. This gives a concrete local transport for strongly connected components; it is not simply a single-arc flip.

At L5, the first branching 2-state component of the clock (23344,32344) translates exactly to the scores (1,1,2,2,4) and (0,2,2,2,4): respectively a strong four-vertex prefix plus singleton, and a singleton then triangle then singleton. The isolated 22345 vertex is (1,2,2,2,3), the first strongly connected tournament score sequence with unique top. Indeed for L<=4 a strong tournament has maximum <=L-2, and uniqueness gives total <=(L-2)+(L-1)(L-3)<binom(L,2); at L5 the unique possible strong top is 3 with remaining scores 1,2,2,2, and every Landau prefix is strict. Thus strong top uniqueness first appears at 5, alongside branching but in a different SCC. This pinpoints the distinction rather than claiming causality.

## Exact enumeration and recursion
Landau zero prefixes are exactly the strong-component cuts, since equality forces all cross arcs directed from the later shore into the earlier shore. Unique maximum of the whole sequence is equivalent to unique maximum in the terminal (highest-score) component. Let C(z) count strongly connected score sequences (singleton included), C_u(z) count those with unique top (singleton included), and S(z) count all sequences including empty. Then
    S=1/(1-C), U=S*C_u.
This is an exact score-level factorization; one must not equate with tournament isomorphism counts A000568 because within-score fibres can be huge. Replay of all nondecreasing Landau sequences through L13:
- L=2: all 1, unique maximum 1, strongly connected unique maximum 0
- L=3: all 2, unique maximum 1, strongly connected unique maximum 0
- L=4: all 4, unique maximum 2, strongly connected unique maximum 0
- L=5: all 9, unique maximum 5, strongly connected unique maximum 1
- L=6: all 22, unique maximum 13, strongly connected unique maximum 3
- L=7: all 59, unique maximum 35, strongly connected unique maximum 9
- L=8: all 167, unique maximum 100, strongly connected unique maximum 27
- L=9: all 490, unique maximum 300, strongly connected unique maximum 87
- L=10: all 1486, unique maximum 925, strongly connected unique maximum 282
- L=11: all 4639, unique maximum 2915, strongly connected unique maximum 921
- L=12: all 14805, unique maximum 9386, strongly connected unique maximum 3056
- L=13: all 48107, unique maximum 30771, strongly connected unique maximum 10292
The unique counts through L9 exactly reproduce the previous block atlas at r1. The primitive first nontrivial contribution to C_u is z^5.

Three old repository roots: [March Erdős-Gallai/Landau score polytope](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721), [October trees-on-five vs four-tournament credit word](https://github.com/eliottcassidy2000/math/commit/0366b53630c12800d92b4ecbd7e70c3172f00d3d), [THM-4744 interval chains / score-fibre distinction](https://github.com/eliottcassidy2000/math/commit/93356203d1f96e64d3c161530eda6a9834fcc450). This is an exact bridge between matrix-margin clock geometry and tournament score structure. It may inform the metagraph counting objective, but does not calculate A000568 or prove an open Erdős problem.
