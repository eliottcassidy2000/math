# Rank-two differences of doubly regular tournaments are odd tripartite trades

The [four-port distance estimate](https://github.com/eliottcassidy2000/math/commit/d5254b8a849e2ee44955f098600a74e4ede506f8) and the [flat-word bound](https://github.com/eliottcassidy2000/math/blob/899a7f0ec25275b8d7bde37fb47d63efd394a1d9/research/lagrange_doubly_regular_decoder_local_coherence_distance_20261212.md) constrain how many marked deck readings can differ. Rank is a different observer: X is invertible, so a difference of measured decks has the same rank as the difference of source sign matrices.

**Classification.** If different doubly regular sign matrices S,S' of order n satisfy rank(S−S')=2, their changed arrows form a complete tripartite graph on three **odd** nonempty parts (with possible isolated vertices). The directions are a signed three-cycle: assign each port a sign and multiply the reference cyclic orientation between its two parts by the product of the two signs. The signed totals on the parts are equal. The number of changed arcs is exactly n, so for part sizes a,b,c,
```
ab+bc+ca = n.
```
On the resulting skew plane S and S' are opposite; on its orthogonal complement they agree.

## The spectral rank-two statement

On the real centered space, divide both S,S' by sqrt(n) to get skew complex structures J,J' satisfying J²=(J')²=−I. Set A=(J+J')/2, K=(J−J')/2. Then AK+KA=0 and A²+K²=−I. The plane im K is preserved by A (because A commutes with K²); on it both operators are skew two-by-two, and anticommutation with nonzero K forces A=0. It follows that K²=−I on the plane. Outside the plane K=0. Restoring scale, C=(S−S')/2 has two nonzero singular values sqrt(n), so its squared Frobenius norm is 2n. Its entries are 0,±1, one sign at each orientation of a flipped edge, so it changes exactly n unordered arrows.

## How an integral sign plane becomes a three-part graph

Choose a pivot C_ab=1, and attach a two-coordinate column v_i=(C_ai,C_bi) to each vertex (changing the common determinant sign convention if necessary). The rank-two skew identity expresses C_ij as the determinant of v_i,v_j. Each coordinate is 0,±1. Nonzero columns lie on four possible unoriented lines: the two axes and the two diagonals. Both diagonal directions cannot appear: their determinant has magnitude two. Thus at most three directions occur; zero columns are isolated and all edges between different directions are changed.

Since C1=0, summing the columns gives zero (the pivot makes the coordinate plane faithful). With just two directions the signed total in each class is zero, so both sizes are even and the number of edges is even, impossible because n is odd. With three directions, using a signed choice of coordinate axes and, if needed, reversing the cyclic order, take direction representatives (1,0),(0,1),(−1,−1). Incorporate the representatives' signs into the class signs. The three interclass determinants give a directed three-cycle, and the two independent sums require the three signed totals to be equal. The three class sizes therefore have identical parity. Because their pair products sum to the odd n, all three sizes are odd.

## A converse test on a given board

Choose three nonempty classes and sign vectors f_A,f_B,f_C supported there, with entries ±1 on their classes. Define u=f_A−f_C, v=f_B−f_C, and C=uvᵀ−vuᵀ. Suppose the signs and cyclic class order are chosen so that S=C on the interclass arcs. Reversing just these arcs gives another doubly regular board exactly when:

1. The signed totals of f_A,f_B,f_C agree (so C1=0).
2. Each internal signed vector is killed by its own induced skew block, S_AA f_A|_A=0, and likewise in B and C.
3. Every exterior row sees equal signed sums into A, B and C.

Indeed 2 and 3 say (S−C) annihilates u,v: all of its interclass arcs there are zero. Thus R=S−C obeys RC=CR=0, so (R+C)²=(R−C)², and condition 1 preserves regularity. Conversely the normalized spectral-plane argument shows R annihilates u,v for a rank-two doubly regular trade, and the conditions follow. Within each class condition 2 is the regularity condition after applying its diagonal sign change, not regularity of the entire original induced order without that marking.

With two singleton parts the trade is exactly a transposition of those labels: their signs agree, they face opposite directions into the third class, and the exterior condition gives identical arrows to every other port. A nontransposition trade therefore needs at least n=1·3+3·3+3·1=15; if there are no singleton parts it needs at least 27. These are necessary arithmetic bounds, not existence claims at those orders.

## Check and interpretation

In the 240-board labeled Paley(7) class there are exactly 2,520 rank-two differences, all transposition pairs; an exact replay selects pairs differing at seven arrows and verifies C³=−7C. The smallest source edit distance in the same enumeration is six, so the lowest nonzero rank is **not** the same as the fewest changed arrows. These checks are not needed for the classification. The marked compression remembers signed orientations between three banks. Replacing this by the corresponding bipartite real-circulation picture misses a genuine parity obstruction.

## Paley(27) attains the three-nonsingleton bound

Let α satisfy α³−α+1=0 over F₃ (the cubic has no F₃ root). In the Paley tournament on F₂₇, use three partite sets
```
A = F₃,   B = 2α+F₃,   C = α+F₃.
```
The three elements of 2α+F₃ are squares: direct reduction gives
```
(2+2α+α²)² = 2α,
(1+α²)² = 1+2α,
(2+α+α²)² = 2+2α.
```
Thus the interclass arrows are A→B→C→A. Each internal three-vertex tournament is a directed cycle. Put all signs equal to +1. Then the switch matrix has rank two, is centered, and has 27 nonzero unordered entries. Its two nonzero singular values are sqrt(27) (skew rank two and Frobenius norm squared 54). For v in its image U the image of v under S agrees with the switch image on the nine selected ports (internal sign sums vanish and interclass arcs agree). The global norm identities ||S v||²=27||v||²=||Cv||² force the remaining coordinates of S v to be zero. Thus the switch qualifies by the converse test. Reversing the 27 cross arrows gives a doubly regular board and has no singleton class, attaining the theoretical minimum. This gives a structural role for 27 in this tournament setting, not an inference about the Collatz orbit of 27.
