# Eleven parity reads recover the 3+21 tournament shuffle

The [oriented-block cyclic-deck result](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md) distinguishes a raw cross-arc matrix from its legal shuffle fiber. On the empty cyclic deck the two oriented blocks are known chains. Every one of the ab cross comparisons is necessary if the fixed queries are individual arcs. But if a fixed query may XOR a chosen set of arcs, 11 bits are necessary and sufficient for 3+20 and 3+21, despite their 60 and 63 matrix slots. The [Golay centroid card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md) supplies the syndrome mechanism. Here it labels *boundary positions* of a tournament, not arbitrary errors on the cross-arc matrix.

## An affine linear staircase-to-boundary dictionary

Let x_ij indicate that B_j comes before A_i in a shuffle of ordered chains A_1,…,A_a and B_1,…,B_b. Let w be the a+b-bit word with 1 in each position occupied by an A. Start with w_0 for A-all then B-all and take e_t to be the t-th coordinate unit vector in 1-based indexing. On every legal matrix,

```
w = w_0 + Σ_(i,j) x_ij (e_(i+j−1) + e_(i+j))     over F_2.
```

An adjacent swap of A_i and B_j changes only x_ij and swaps the two word bits at positions i+j−1 and i+j: exactly i−1 earlier A's and j−1 earlier B's precede them. All shuffles are reachable by those swaps, proving the identity. Thus the XORs of cross-arc antidiagonals give the derivative of the boundary word. This does not linearize arbitrary binary matrices as legal shuffles; the constant-weight condition is essential.

More generally the differences of weight-a words of length L=a+b are exactly the even words of weight at most 2min(a,b): after assigning half the differing positions to each support, the remaining shared positions can be filled iff that weight bound holds. So a boundary-linear sketch has to avoid precisely these differences in its kernel. This criterion does not exclude other sketches acting directly on the raw arc array.

## Golay remainder at lengths 23 and 24

Read the 11 coefficients of the polynomial remainder modulo
```
g(z)=z^11+z^9+z^7+z^6+z^5+z+1
```
of the first 23 word bits, numbered from z^0. A known affine offset w_0 is free; each report digit is a parity of chosen cross arcs. The kernel on length 23 consists of the polynomials u(z)g(z) with deg u≤11. The full nonzero weight spectrum is 7:253, 8:506, 11:1288, 12:1288, 15:506, 16:253, 23:1, obtained by XORing the 12 shifts of g over all 4,096 choices. In particular it has no nonzero word of weight≤6. At length 24, two words with the same parity have the erased last difference bit determined by their first 23. Therefore any nonzero even difference of length 24 in the kernel still has weight at least 8: a weight-7 first part needs the final parity bit. This is extended binary Golay in polynomial coordinates.

Both 1,771 triples at length 23 and 2,024 triples at length 24 give distinct syndromes. Both counts exceed 2^10, proving optimality even among arbitrary fixed binary reports. At length 23 the complete bank of supports of size ≤3 fills all 2,048 syndromes. At length 24 the 24 unused triple syndromes are exactly the singleton syndromes, because any two distinct odd words of weights one or three differ in nonzero weight at most six. No change of basis on the original tournament vertices is needed. Recover the boundary word by looking up the syndrome and then fill in the cross arcs from the order.

## Exact reliability budgets for the same two fibers

Keeping binary parity reports but allowing faults, one erasure needs exactly 12 outputs, one wrong output needs 15, and one wrong plus one known erasure needs 16. For an erasure, puncturing any one report must still distinguish the messages, giving 11 remaining bits; append a total parity. For one wrong output, disjoint radius-one balls require M(L+1)≤2^L for M=1,771 or 2,024 messages and output length L. It fails for every L≤14, and the [15,11,3] binary Hamming encoder gives 15 parity outputs: use a four-row parity check whose columns are the 15 nonzero four-bit labels. For one wrong plus one erasure, puncturing any one coordinate must leave a one-error code, giving L≥16; extend the Hamming encoder by overall parity. The bounds are on errors in the *already computed parity outputs*, not flipped raw arcs or unavailable individual arc reads.

Replay: enumerate all 4,096 multiples of g with XOR, then enumerate every triple position set at sizes 23 and 24. For a set w, scan its positions; when an A occurs, toggle positions i+j−1 and i+j for every earlier B_j, starting from w_0. The boundary formula and syndrome counts agree for all 3,795 triples, including the 23rd/24th position. This is a labeled transitive shuffle result, not an identification of unrooted tournament metagraph vertices, the 64 tilings, or a full Witt frame.
