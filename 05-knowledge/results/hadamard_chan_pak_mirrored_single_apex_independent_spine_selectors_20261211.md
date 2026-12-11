# A mirrored spine gives independently selectable tournament centers at a fixed physical gap

This is an all-order construction inside one apex over a transitive spine. It is not arbitrary absolute coverage. In particular the larger center banks here carry a gap that grows as a power of four; a fixed +2 needs a genuinely different interface.

## Counting and the physical move

Write the transitive spine in order, with bit 1 for a vertex pointing to the apex and bit 0 for an apex outneighbor. A Hamiltonian path is determined by the subset of the spine before the apex: both halves must be increasing. If the last vertex before the apex is at i and the first after at j, the boundary requires w_i=1 and w_j=0. There is one such split when j=i+1, and 2^(i−j−1) splits when j<i. Include the two end possibilities. The forward splits and end possibilities contribute 1 plus the number of consecutive 01 occurrences. Thus
```
h(w)=1+F(w),
F(w)=sum_{j<k, w_j=0,w_k=1}[ 2^(k−j−1) + 1_(k=j+1) ].
```
Flipping the spine arc between adjacent vertices just exchanges their spine order. This physically changes the word from 01 to 10 if their apex contacts were different; it does not edit the apex arcs. For a marked 01 starting at i, the decrease is
```
Δ_i = 2(1+A_i+B_i),
A_i = sum_{j≤i−2, w_j=0} 2^(i−j−2),
B_i = sum_{k≥i+3, w_k=1} 2^(k−i−3).
```
The marked adjacent pair costs two. A more distant zero/one contributes the difference between consecutive powers of two. At distance one from the marked block the extra adjacency term cancels that difference.

This gives the complete marked local-gain fiber: at decrease 2g choose any ordered pair of nonnegative integers with A_i+B_i=g−1 and freely choose the two immediate neighbor bits. Remove the all-one prefix and all-zero suffix, which are singleton source/sink factors. Each of the 4g choices then gives a distinct marked word on its remaining spine (on the high side), and these exhaust the fiber. This is a count of *marked words*, not unmarked isomorphism classes. Converse swaps A_i,B_i and exchanges/complements the immediate-neighbor bits; the fiber has 2g+1 converse classes for g odd and 2g for g even. For g=1, the only numerical edges are 1↔3, 3↔5, and 9↔11, regardless of size.

## How two flips cancel a mixed response

For two disjoint marked 01→10 steps with start distance d≥2, the mixed count difference is 2 if d=2 or 3, and 2^(d−2) thereafter. This follows by reading the second step's one as it moves inward in B_i. Reverse either move to reverse the sign of the mixed difference. So separated singleton flips do not act independently; two opposed moves at equal distances from a third do. More generally all higher mixed differences for disjoint swaps vanish because F is quadratic in the vertex bits.

For a simple physical bank use core words 100101, 010110, 101001, 011010, with a fixed 1 before the core and a fixed 0 after. The first selector flips the two outside pair arcs; the second flips the middle arc. Encode a left prefix by reading the complement of the binary digits of x, high to low, and a right suffix by reading the binary digits of y, low to high (zero means empty). Let K(x) be F of the left prefix plus x mod 2. By reverse-complement symmetry the right suffix contributes K(y). The four counts are
```
H, H+D, H−E, H+D−E,
H=19+83x+53y+256xy+K(x)+K(y),
D=30(y−x), E=4+8(x+y).
```
Indeed each zero in the left prefix contributes its place weight times the binary sum of the central one positions; each suffix one does the reflected calculation. Prefix to suffix contributes 256xy. The central binary weights for the four words with spacers are (83,53), (53,83), (75,45), (45,75). In particular x=y gives an exact neutral move preserving the physical E switch; x=1,y=2 gives 723,753,695,725. Conversely the requested signed shift and gap select x,y simultaneously when S=(E−4)/8 and D/30 are integers with |D/30|≤S and the same parity as S. The target's absolute count is not an independent coordinate on this three-slot family.

## Arbitrarily many distinct centers with one preserved gap

Take r mirror pairs of two-vertex blocks, at distances 2,4,…,2r from a center block, and the same fixed 1 and 0 spacers. For every mirror pair choose 01 on one side and 10 on the other, arbitrarily and independently. There are r physical selectors, each flipping two outside arcs. Place 01 (high) or 10 (low) at the center. The physical central switch has the same gap for all side words:
```
E_r=4^r(1+2(x+y)).
```
In fact the nearest mirror pair contributes 1 to A_i+B_i; mirror pair j≥2 contributes 3·2^(2j−3), whichever side is 01. Adding the marked pair gives 4^r before the external contributions. The fixed spacers make those contributions 2^(2r)(x+y) to A_i+B_i.

Set y=0 and choose x=2^(4r+5). Subtract the fixed K(x) from each high count. It takes the form x·C(w)+h(w), where w is the core and both spacers, C(w)=sum_k w_k 2^k in spine order, and h(w)<x since there are at most 2^(4r+4) apex splits. Therefore the quotient on dividing by x reads the *entire* marked word. This gives 2^r distinct pairs with the same physical gap, on tournaments of order at most 8r+11. The noncentral moves need not have additive count shifts relative to one another: independence here means the center-gap survives every subset and every bit can be decoded from the count. This is an exact separation of selection and error correction, but does not claim an arbitrary prescribed gap or arbitrary absolute target. The fixed-gap fiber above explains why one cannot simply tune this local spine move down to +2 after placing a large target.

Replay: 256 literal apex partition checks, 16,384 exact inversion checks on the three-slot family, and 6,120 checked instances across the variable-rank mirror bank.
