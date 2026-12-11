# A common absolute-height interval with half the tournament contacts prescribed

The [four-bin interval read](https://github.com/eliottcassidy2000/math/commit/0f10c889d3ccfe5a7c2a8ca7b196c077b74ac422) can be made independent of a second digital control. Fix six initial B ports. Thereafter force **every other contact** arbitrarily, beginning with the second available position. For every such forced tape, the free contacts still fill the same nondegenerate normalized height interval. At finite order this gives a target-first approximate height selector that preserves an arbitrary prescribed alternating subsequence of physical contacts, as well as the literal +2 mate.

Set q=3/4, r=2/3, I=6, K=1+2r^I and W=q^I/[4(1−q²)]. In the normalization F=P₁+P₂ the common interval is
```
[K q W, W].
```
Its length is positive, and the binary word starts with B^I. Multiply by 2832 to read the normalized tournament count. This does not assert that the reserved contacts yet program any particular congruence.

## A sharper influence bound after the guard

From the exact first-visit read
```
F(a)=1/4 sum_j a_j q^j + 1/6 sum_(j<k) a_j a_k (1/2)^j q^(k−j)
```
put w_i=q^i/4. The change B→A at i≥I, divided by w_i, is
```
1+(2/3) sum_(I≤j<i) a_j r^j +(2/3) r^i sum_(k>i) a_k q^(k−i).
```
The two sums before the factors 2/3 contribute at most 3(r^I−r^i) and 3r^i, respectively, using 1/(1−r)=q/(1−q)=3. Thus every influence lies in [w_i,K w_i], irrespective of the free and forced bits.

The free slots are I,I+2,I+4,..., and the reserved slots are I+1,I+3,.... At a free choice i, keep the entire reserved tape fixed and compare its two child intervals, taking all the remaining free bits B or all A for the endpoints. The change from flipping i is at most K w_i. Changing all later free bits from B to A adds at least q²/(1−q²) times w_i, namely (9/7)w_i. Since K=857/729<9/7 the child intervals overlap, and their diameter tends to zero. This gives a greedy decoder for any point in the full range for that tape.

The starting total free weight is W and reserved weight is qW. Even the highest lower endpoint, with all reserved bits A and all free bits B, is at most KqW by the influence estimate. Even the lowest upper endpoint, with all free bits A and reserved bits B, is at least W. Since Kq<1 these ranges share the claimed interval. This argument is uniform over all prescribed tapes.

## Finite tournament lift

To honor any finite specification in the first d positions, complete the reserved tape with B and choose the free bits via the interval decoder. The cylinder span after d positions is no more than K times the geometric tail of the free positions, hence O(q^d). The endpoints for the completed finite reserved tape and a constant free suffix are rational, by geometric sums. Append the B tail of length s and use the four-bin estimate: the normalized height error is O(q^d+q^s). For d≈s it is exponentially small in the order. The unbounded-port symbolic cancellation remains exact for all these choices, so the two resulting integer counts always differ by exactly two.

The important new control is *reserved contacts*: earlier interval selection spent the whole word on height. Here one out of every two contacts remains freely specifiable with no loss of a common normalized target interval. Identifying a second read on those contacts is a separate arithmetic problem.
