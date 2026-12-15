# Why the eight-million cap-six chart needs 24 fixed interval sums

[Cauchy's exact replay](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md) closes the [23–24 interval-count bracket](https://github.com/eliottcassidy2000/math/blob/07fc972006a104251abe0342a43ee25607e1ea80/research/gilbreath-cap-six-interval-sum-cut-budget.md) by testing all isolated endpoint pairs. Here is a shorter **analytic** lower bound. It uses only the first forced packet, two touching junctions of the interval family, and the 45 compulsory cuts.

Use normalized success bits, so the first two bits are required to equal 1. The other 23 requirements are that an interval contains a 1. Their half-open endpoints, from the parity replay at depth 171, are
```
[2,4) [3,5) [4,34) [5,35) [6,36) [7,165) [8,817)
[9,1252) [10,1253) [11,1254) [12,2719) [13,2720)
[14,46622) [15,46623) [16,94994) [17,94995) [18,584515)
[19,895344) [20,895345) [21,895346) [22,1451691)
[23,1451692) [24,1451693).
```
They have strictly increasing starts and ends, and length at least two. Boundary 1 is not essential because swapping the two forced bits changes nothing. Boundaries 0 and 2, and every displayed interval endpoint, are essential by the adjacent-swap test, giving 45 addresses. The upper bound is the 23 listed counts plus one count of [0,2).

## Two facts about any exact query graph

A query [l,r) is the edge lr on prefix boundaries. Take a binary potential v constant on components of this graph. Its integer jumps z_i=v_(i+1)−v_i give an invisible difference: summing z on any queried interval telescopes to zero. If z is prescribed, one can arrange two binary words X and Y=X−z by requiring X_i=1 at each rise and X_i=0 at each fall, with all other values free.

1. **Boundaries 0 and 2 must be in the same component.** If not, choose v_0=0 and v_2=1, and give v_1 its forced value if its component is named, anything otherwise. There is no fall in the first two sites. Put X=1 everywhere except at falls, so X satisfies the two forced bits and every other interval: falls cannot be adjacent. But Y loses one required initial bit, giving an invisible safe/unsafe pair.
2. **A touching junction must see both sides unless its component meets the forced packet's boundaries.** Suppose c is both a left and a right interval endpoint, and its component misses {0,1,2}. If that component is entirely at or left of c, set v to zero on it and one elsewhere. Consider the clause I starting at c. Inside I there is just the rise at c. Set X equal to one at that rise and zero elsewhere in I; then Y is zero throughout I. Outside I put X=1 except at falls. Earlier clauses either contain the rise or lie wholly before I, where nonadjacent falls cannot kill a clause of length at least two. Later clauses extend beyond I and hit a 1 there, because there are no more falls to the right. The forced packet is unaffected. Thus the bank fails. If the component is entirely at or right of c, use v=1 on it and zero elsewhere and take the clause ending at c. The last position of I is now its only rise, and reflecting the same previous/next reasoning produces the witness. Consequently the component must have a boundary strictly below and strictly above c.

## Count the available components

With 23 distinct queries there are at most 46 covered endpoints, including all 45 essential addresses. If 46 are covered, the graph is a matching. In this case 0 and 2 are paired by fact 1. A junction at 4 or 5 cannot see both sides within a pair, so by fact 2 it must be paired to the only possible remaining boundary of {0,1,2}, namely 1. The same address cannot be paired to both.

If exactly 45 are covered, they are all essential and hence exclude 1. There is just one three-vertex path component and every other component is a pair. By fact 1, no pair containing 4 or 5 can touch 0 or 2. Thus both junctions have to belong to the three-vertex component. That component cannot also contain both 0 and 2, because it has only three members, so it misses the forced packet. At most one of 4 and 5 can see both sides within a three-vertex component. Fact 2 again rules out the bank. Therefore the exact price is 24.

The proof permits arbitrary endpoints outside the essential list, arbitrary nonlinear decoding, and full exact contiguous counts, but not arbitrary weights after normalizing the success bits. The cap and parity remain supplied. The proof is about all admitted rows, not just certifying the actual prime row or the infinite wall.
