# All-r one-lie local comparator strategy within ONE of optimum: two dyadic batches

Cycle 141/223 · 000126 (manifest title only; independent graph parity and alphabetic trees). Improve previous all-size additive gap3 to **gap1** using exact dyadic packing over the distinguished star-boundary path.

For r≥4, d=r(r−1)/2 and b least integer 2^b≥d+b, optimal one-lie adaptive number lies between d−1+b and d+b, for all r. The prior finite certificate proves the lower value through42; this pass is an analytic all-size upper bound only one query away.

## Ordered group capacity
Use exactly the path of 125, with consecutive marked groups of tree lengths r−1,r−2,...,2, all endpoints star0. Put L=r−1, A=2^h, h=ceil log₂L. Round each group size g up to w(g)=2^ceil(log₂g), and give the dummy no-tree-fault candidate weight1. Total rounded capacity
 W=Σ_{g=1}^L w(g)=AL−(A²−1)/3.
This follows by summing dyadic levels. Since d=L(L+1)/2, complete the square to obtain
 W−(3/2)d = −(3/4)(L−2A/3+1/2)²−A/2+25/48.
In particular W+A/2≤(3/2)d+25/48.

A consecutive group list with rounded capacity plus dummy≤2^k can be identified in at most k clean binary comparisons including the internal fault location: allocate each group a block of w(g) consecutive leaves in a depth-k binary tree, in decreasing weight order and dummy last. All previous block sizes are multiples of current block size, so allocation is dyadically aligned; each is a single prefix. Binary splits above group prefixes are intervals of consecutive groups (dummy at end), hence legal star0 comparison chords; once a real group is isolated, use ≤ceil log₂g internal queries by the exact 125 construction. Prune unused leaves/unary nodes. This is an alphabetic Kraft construction, no fractional capacities.

## Two-batch lemma
The real groups (total W−1) can always be packed into TWO nonempty consecutive batches with rounded weights ≤2^b−1 and ≤2^(b−1)−1 respectively.
If W≤2^b, put all except last group into first, last group (size2) into second; b≥4 makes both feasible. Otherwise greedily fill the first batch to its largest prefix with total ≤2^b−1. Let p be the next group's rounded weight. Earlier weights are multiples of p; consequently first-batch sum must be exactly 2^b−p. Also p≤A/2: all groups with weight A have total A(L−A/2), and d−that total=(L−A)²/2+L/2>0, so they fit into first capacity 2^b−1 before the stopping point (2^b≥d+b). Remaining sum W−1−2^b+p≤2^(b−1)−1 because W+p≤1.5d+25/48<1.5·2^b. Here the positive b margin outweighs 25/48. This proves the lemma without checking r one by one.

## Actual adaptive protocol
Read d−1 tree comparisons as before. Query the first batch as a whole (a chord joining its star0 end labels). If normalized answer1, the one lie is spent: either a tree error is in this batch or the query itself was the lie; with the capacity lemma plus dummy, k=b clean comparisons suffice. If answer0, no tree fault is in first batch, since such an error leaves no spare lie. Query the second batch. If answer0, there was no tree fault. If answer1, error lies in second batch or the second trigger was the lie, hence clean search with k=b−1. In both positive cases the first d−1 plus respectively (1+b) or (2+b−1) ≤d+b. All reads are binary local comparisons.

One subtle repeat avoidance: the positive triggering chord already measured its entire batch, so if the alphabetic decoder proposes that identical whole-batch-vs-dummy split, substitute a chord extending the batch by one adjacent group outside it. This comparison uses two star0 boundary labels, is fresh, and has exactly the same true response on the remaining candidates (no tree error outside the batch). Both batches are proper, so an extension exists. It cannot be the earlier disjoint rejected batch chord. The whole-batch query occurs at most once along a clean path; all subsequent tested intervals shrink properly or are disjoint. Interior-prefix repairs from125 use nonstar labels and therefore never collide with these group tests. This completes the no-physical-reread proof.

The lemma was also independently tested by integer greedy capacities at every r≤10,000 with no failure; the above proof establishes every r instead of extrapolating. At r42, W=1259,b10, batch weights992 and266; those were obtained by the exact greedy rule, with 1 dummy in either positive branch. This achieves the analytic bound871, while the independent 122 decision tree achieves870.

Historical roots: [uniform dyadic image packing](https://github.com/eliottcassidy2000/math/commit/866a27fb863bb00ef5eebb85d869ac8878919a35), [ordered tournament nested Kraft](https://github.com/eliottcassidy2000/math/commit/3439be7e2d5347a04c76ef508ddca9e9e75d2917), [Gilbreath two-batch ballot law](https://github.com/eliottcassidy2000/math/commit/f097fe13f970862d7277dce80356aaa3c023ff53). This uses exactly the remaining capacity and first wrong-edge register, as in the peer marked Gilbreath branch closures. The final gap of one is a concrete next target, not claimed already closed.
