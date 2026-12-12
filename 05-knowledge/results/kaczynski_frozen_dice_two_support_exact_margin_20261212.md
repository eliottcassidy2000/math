# The exact frozen-dice radius for two-point anchors with one common bias

2026-12-12. [Shannon's volume argument](https://github.com/eliottcassidy2000/math/commit/5e80bc47accb17eaf44209a514abdb9819c735a1) bounds the all-pattern extension margin for unrestricted frozen anchors by (e+o(1))/k. The following class has an exact answer and gives an unrestricted lower construction: k anchors, each with two support levels, and one common probability p in (0,1) on the lower level. The radius is positive **if and only if** their support intervals are strictly nested. With nesting, put a=|2p-1|, u=floor(k/2), and v=floor((k-1)/2). The exact radius is
```
r(k,p) = 1/[1+2v+2u(1+a)/(1-a)].
```
For k>=2 this is uniquely maximized in p by fair anchors p=1/2, giving 1/(2k-1). This includes an explicit new die for every prescribed sign pattern. It does not optimize all frozen anchors or even unequal biases across the two-point anchors.

## Nested or no centered cube

Write F_i(x)=E sign(x-D_i) for a test label x. The three levels of F_i are -1, 2p-1, 1, with midpoints at exact support labels. All margins of an arbitrary new die lie in the hull of the comparison path. Conversely each hull point is a mixture of test labels chosen from the path plateaus. A common increasing relabeling permits all plateau tests to use integer labels; for fair or rational anchors and rational targets the new die can be made fair with repeated faces.

If the ordered pairs of support endpoints for two anchors are coordinatewise comparable, the corresponding F_i are pointwise ordered because the lower-level mass is the same. This includes a tie in either endpoint. Then one requested opposite sign pattern is impossible and the centered radius is zero. Thus positive radius requires pairwise strict nesting. Ordering the first endpoints increasingly then orders the second endpoints decreasingly, so all first jumps precede all second jumps.

## The suffix gauge

We may replace each label by its negative to assume 2p-1=a>=0; this sends the comparison hull to its negative and does not change the radius. Let s_j be the vector which is zero in the first j coordinates and one thereafter, j=0,...,k-1. In the nesting order, the first-jump path and the reverse second-jump path give exactly the hull vertices
```
a*1 - (1+a)s_j,    a*1 + (1-a)s_j,     j=0,...,k-1.
```
The joint midpoint a*1 adds no vertex. Thus for a candidate margin vector x the hull condition is
```
sum_j [ (c_j)_+/(1-a) + (-c_j)_+/(1+a) ] <= 1,
c_0 = x_1-a,     c_j = x_(j+1)-x_j   for 1<=j<k.
```
This is an asymmetric cross-polytope in the suffix basis: along each basis direction use the corresponding nonnegative barycentric mass, with leftover mass at a*1. At p=1/2 the condition reduces to |x_1|+sum of successive absolute differences <=1, so the alternating corners are the worst.

For general a>=0 the gauge is convex, so its maximum on [-r,r]^k is attained at a corner. For either starting sign the largest transition cost occurs by switching at every step: transition directions must alternate, and deleting a switch from the end of the list of actual switches only removes a nonnegative cost. Starting negative costs at least as much in the first coordinate, because (r+a)/(1+a) is at least (a-r)/(1+a) if r<a and at least (r-a)/(1-a) if r>=a (use r<=1). Starting negative also gives at least as large a transition cost, since increases cost more and, when k-1 is odd, it has one more increase. The maximum is therefore
```
(r+a)/(1+a) + 2r*[u/(1-a) + v/(1+a)].
```
Equating this to one gives the claimed radius. As in Shannon's argument, realizing the margin threshold in every orthant is equivalent to containing the centered cube: compare support functions by choosing the orthant matching the test functional.

## Exact small receipt

For k=4,p=1/2 choose old support endpoints (2,16),(4,14),(6,12),(8,10). The integer plateau test labels include all suffix vertices and the center. For any orthant take x_i=±1/7. Its suffix coefficients are in (1/7) Z and their absolute sum is at most 1, so a new fair die of seven faces suffices, using the matching suffix-test labels with multiplicities and filling slack with a central plateau. The labels never tie with an anchor. In general, use the gaps between successive even integer support labels and 2k-1 equally probable new faces for the unbiased design. The alternating corner spends all 2k-1 units; no larger radius fits these old dice. For a common bias p=3/4 and k=4 the exact answer drops to 1/15, even though the old label order is identical.

Archive cues: [suffix cone certificates](https://github.com/eliottcassidy2000/math/commit/2c88c98a), [palindromic mirror-ledger collisions](https://github.com/eliottcassidy2000/math/commit/23a17119), and [monotone gauge interpolation](https://github.com/eliottcassidy2000/math/commit/b85e2264). Here the suffix coordinates themselves are enough: there is no need to estimate the volume of an unknown hull in this class.
