# Geometric spacing gives the sharp finite marked-subdivision budget

The [marked metric result](https://github.com/eliottcassidy2000/math/commit/feb6de2de4d5a949ca3fe764e337e7b4ea1cca0c) shows that subdividing a terminal edge of price W preserves its terminal distance and lowers its adaptive noisy-read burden towards (e+1)W. The exact design question is how to place a *finite* number of new readable vertices.

**Theorem.** Split the edge into m positive-priced serial pieces, with total W. The best adaptive worst-case cost against e erroneous replies is
```
(e+1) W + e W/(2^m−1).
```
For e>0 the unique optimal multiset of segment prices is proportional to 1,2,4,…,2^(m−1); their spatial order does not matter. In particular equal subdivision gives an excess eW/m, whereas optimal placement makes the excess exponentially small in the number of readable marks. For positive integer segment prices with m≤W, the exact optimum is instead
```
(e+1) W + e ceil(W/(2^m−1)).
```
The nonadaptive optimum remains (2e+1)W in either case. We are placing observation marks on one already-priced path, not changing its terminal metric, and no arithmetic occurrence is assumed.

## Continuous placement

On a subdivided path the primitive edge parities are independent and the target is their XOR. The [exact weighted noisy parity formula](https://github.com/eliottcassidy2000/math/blob/cf4e0ee172822c66df1375e61a7ba85a28f062d9/research/gilbreath-weighted-adaptive-parity-repeated-reads.md) orders prices w_1≥…≥w_m and charges the surcharge eD, where
```
D = max_i (w_i−S_(i+1)),   S_i=sum_(j>=i) w_j .
```
Therefore S_i≤2S_(i+1)+D, with S_(m+1)=0. Iteration gives W≤(2^m−1)D. Equality requires all m inequalities to be tight, which imposes w_i=2^(m−i)D. These prices attain the bound and are positive. If the metric closure is also available, simulating its fresh edge calls along the path shows it cannot improve the optimum.

## Discrete placement

For integer W, D is integral and at least ceil(W/(2^m−1)). Choose that integer as D and start with the geometric vector (2^(m−1)D,…,D), which has at least W total. To reduce its total by one without violating the cap D, decrement the *last occurrence of the current largest entry*, whenever the sum is above W. This preserves order and positivity. A coordinate earlier than the decremented one that is not the immediately previous coordinate still has an undecremented largest term in its suffix, so its own tail deficit stays nonpositive. If the immediately previous coordinate exists, it exceeds the decremented entry by one, hence its tail deficit is at most one, which is allowed since D≥1. The changed coordinate's deficit decreases and later deficits are unchanged. This reaches exactly W and proves sufficiency.

## Examples and scope

With three segments and total price 7 the placement (4,2,1) costs 15 against one lie, compared with 49/3 for equal real prices 7/3. For integer equal-as-possible prices (3,2,2) the exact cost is 16. For a single price-2 edge refined into two real segments, changing (1,1) into (4/3,2/3) lowers the one-lie budget from 5 to 14/3. These are observation prices; if permitted mark locations are restricted, the geometric optimum may fail to be feasible.

If m is the maximum number of segments rather than the exact number, using as many as possible is optimal (up to W in the integral case); the formula is nonincreasing in m. The geometric spacing is a resource-allocation result driven by the cost credit from later queries, not a conclusion about parity dynamics or prime gaps.