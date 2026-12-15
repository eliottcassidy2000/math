# Two boundary edits cannot discount the opposite arm when both Pascal blocks have size at least four

This extends the [incomparable one-exclusive-bit calculation](https://github.com/eliottcassidy2000/math/blob/eb29054c4a9031fc6ea5b567e30620554c34d3b1/research/gilbreath-pascal-mask-incomparable-single-exception.md). Assume a dyadic duration T divides the width and strip common address bits using the [fixed-address factor theorem](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md). For incomparable addresses with m and n exclusive bits, put A=2^m,B=2^n. If A,B≥4, **allowing up to two edits on one side does not reduce the minimum number A+B−2 on the other**. In addition, no mask uses at most A−1 incoming and B−1 terminal edits. These are separate lower bounds, not a complete frontier for all m,n.

## The raw rectangle accounting

In the terminal (F) basis, the pure terminal word is a cross with origin deleted: row zero and column zero, with A+B−2 points in an A-by-B board. An incoming edit toggles an upper-submask rectangle Q with lower corner (a,b): all row masks containing a and column masks containing b. If its row/column sizes are R,S, the overlap with the cross has size
```
1_(a=0) S + 1_(b=0) R − 2·1_(a=b=0).
```
A mask improves upon the pure word only if the symmetric difference of its toggled rectangles contains strictly more cross sites than off-cross sites. Interchanging the two boundaries preserves the problem, since their change of basis is the involution J and the target in the other basis has the same cross shape.

For one rectangle the claim follows by inspection of the overlap: touching just one arm costs at least a factor four off that arm's direction, and the whole board has AB≥2(A+B−2). For two rectangles there are only the following types.

* If neither meets the cross, their symmetric difference does not meet it. If both touch just the same arm, their difference still has the entire transverse factor of size at least four, so cannot favor the cross.
* If one touches the horizontal arm and the other meets neither arm, give the first size A·S and the second U·V with U≤A/2. Their intersection is no larger than U min(S,V) and does not meet the cross. The excess of off-cross over cross sites is at least (A−2)S+UV−2U min(S,V)≥(A−2−U)S≥0. The transposed case is identical.
* If they touch opposite arms without containing the origin, the first has size A·S and the second U·B with S≤B/2, U≤A/2. Their intersection has size US and does not meet the cross. The excess is (A−2)S+U(B−2−2S). If the second coefficient is negative, the expression is bounded below by its value at U=A/2, which is A(B−2)/2−2S≥0. If not, both terms are nonnegative.
* If one is the whole board, the difference is the complement of the other. If the other touches neither arm the excess is at least 3AB/4−2(A+B−2)≥0. If it meets the horizontal arm, the excess is (A−2)(B−S−2)≥0 because S≤B/2; transpose for the vertical arm. There cannot be two distinct whole-board edits.

Using no edits attains the pure cost, so these inequalities prove equality of the first three conditional minima, for incoming budgets 0, 1 and 2. The proof uses exact overlaps, not disjointness of the two edit supports.

## The missing near-corner budget

In the mixed coordinates from the [single-flip rectangle proof](https://github.com/eliottcassidy2000/math/blob/ae808ea03e36f8e5982c02d1edd022d157fd24f5/research/gilbreath-arbitrary-boundary-traces-and-exact-carry-masking.md), take the monomial basis on the m coordinates where the first address is 1, and the terminal basis on the other n coordinates. The target is all ones except at (0,0). If not all rows and not all columns are touched, the only possible untouched row and column are row zero and column zero, respectively. Under budgets A−1 and B−1 there must then be exactly one incoming edit in every other row, and exactly one terminal edit in every other column. To supply the demand along column zero the incoming edit in each nonzero row must use raw column index zero; its effect is the entire row. Likewise terminal edits must fill their entire columns to supply row zero. The effects cancel at every nonzero/nonzero intersection, which is forbidden by the target. This proves the joint lower bound.

For A=B=4 these bounds certify the exact frontier (0,6),(3,4),(4,3),(6,0). The mixed witness for complemented submask addresses 3 and 12 uses incoming indices {0,5,10} and terminal indices {0,6,9,15}; swapping the boundaries yields the transpose. The finite 4×4 frontier and geometric witness were also obtained independently in this project. The new bounds above hold for every larger pair of exclusive blocks, even where enumerating all terminal words is impractical. For replay, directly compute the overlap formula for all single and paired rectangles; summing and subtracting twice the intersection checks over 880,000 such rectangle pairs for A,B from 4 through 16 and selected larger powers of two. Nothing here certifies that raw masks occur in a consecutive-prime packet.
