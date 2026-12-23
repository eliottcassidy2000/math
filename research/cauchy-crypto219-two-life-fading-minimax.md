# Exact two-life fading game: volume bound plus at most one chip

Ordered cycle 37/223, 000219 README at a9d52cd52f439085d5bcb306a8c318cd258878e9. Standalone minimax binary layer game inspired by gradual facet fading. It is not the container geometry of the polyhedron diameter theorem.

There are a chips with one life and b chips with two lives. In every round the maintainer assigns each surviving chip to lose one life under exactly one of two possible choices, and an adversary selects one choice. The maintainer sees previous choices before assigning losses for the next round. A chip disappears when its lives reach zero. Let F_t(b) be the least initial a with which the maintainer guarantees at least one survivor after t rounds. Equivalently the labeled path tree is covered by adaptive columns accepting at most one loss per two-life chip. The exact result below is for this unrestricted abstract binary game, not a claim that geometric facet states can realize arbitrary assignments.

**Theorem.** For every integer t>=1, b>=0, put x=floor(b/2), y=ceil(b/2), z_+=max(0,z). Then

F_t(b)=(2^(t−1)−t x−y)_+ +(2^(t−1)−t y−x)_+.

In particular, the pure two-life minimum B_t is either ceil(2^t/(t+1)) or exactly one more. Write v=ceil(2^t/(t+1)); take B_t=v iff v is even OR (t+1)v−2^t>=t−1. Otherwise B_t=v+1. This shows exactly when the elementary binomial volume argument loses one integer chip. Thresholds for t=1..13: 1,2,2,4,6,10,16,30,52,94,172,316,586. At t=8 volume predicts 29 but 30 is necessary and sufficient; t=11 similarly 171→172.

## Exact recurrence and why the balanced split is minimax-optimal

Base F_0(0)=1 and F_0(b)=0 when b>0. Partition the two-life chips into x losing under left and b−x losing under right; the one-life chips can be assigned optimally between the two choices. In the left child there are b−x two-life chips and x newly one-life chips in addition to the assigned old ones; the other child reverses x and b−x. The exact recurrence is

F_t(b)=min_{0<=x<=b} [(F_(t−1)(x)−(b−x))_+ +(F_(t−1)(b−x)−x)_+].

This is necessity and sufficiency, since the two child requirements are independent given the split. The function F_t is integer, nonincreasing (extra two-life chips do no harm) and discrete convex in b. To establish convexity inductively, suppose F=F_(t−1) is convex. At fixed b the two summands are discrete convex as functions of x (positive-part maximum with zero and subtraction of an affine term), and their sum is symmetric about b/2, so a balanced x attains its minimum. To prove the output convex, put h(k)=F(k)−k. Then h is convex, integer and strictly decreasing by at least one per step. The even values of the output are 2 h(k)_+, and the odd value at 2k+1 is (h(k+1)+1)_+ +(h(k)−1)_+. When h(k+1)>=0, this equals h(k)+h(k+1), the exact linear interpolation of the even values. When h(k)<=0, both terms are zero. Only when h(k)>0>h(k+1) is an interpolant changed: the value is h(k)−1 and the adjacent slopes are −h(k)−1,−h(k)+1. The previous slope is at most −h(k)−1 by convexity of h and h(k+1)<=−1; later slopes are zero. Thus all slopes are nondecreasing. Base F_0 is trivially convex. This proves every optimal balanced split asserted by the recurrence.

## Closed formula induction

Let R_t=2^t/(t+1) and Q_t=ceil(R_t)+1. The displayed theorem's formula equals 2^t−(t+1)b for b<=R_t−1 (both terms then positive or zero), and equals zero for b>=Q_t (both terms nonpositive). Verify t=1..8 directly with the exact balanced recurrence (finite table above). For t>=9:

R_(t−1)−R_t/2 = 2^(t−1)/(t(t+1)) >= 256/90 > 5/2.

This gap increases for t>=9. If b<=Q_t, then max(x,y)<=R_t/2+3/2 <=R_(t−1)−1. Thus both child F values equal the untruncated linear volume expression by induction, and the recurrence yields exactly the displayed formula. If b>Q_t, monotonicity and F_t(Q_t)=0 prove the result. The formula simultaneously gives the threshold and the deficit from the plain volume bound, without an exponentially branching search.

**Interpretation:** each one-life chip can cover at most one leaf of a t-round binary tree; each two-life chip can cover t+1 leaves. Those volumes give a+(t+1)b>=2^t as a necessary condition. The integer balancing obstruction above is the entire additional cost for an all-two-life initial bank. This exact minimax layer grammar is not an assumption about facet intersection patterns. For more than two lives (many fading levels), the multidimensional convexity analogue is not established here.

Exact replay directly minimized over EVERY first split for t<=13 and all b up to the threshold (1304 state comparisons); compared large-integer balanced recurrence with the formula near the threshold for t<=130 (906 more). No floating point decisions. The proof is for all rounds.

## Three archive roots and peer
- [March k-nacci cascade, topology by binary halving](https://github.com/eliottcassidy2000/math/commit/56cda80471798bb216bcc9f2036b4cfa7c3ef881): exact rounding correction on the halving hierarchy, distinct from root convergence.
- [May Zeckendorf nonconsecutive pairing and tournament independence](https://github.com/eliottcassidy2000/math/commit/bf43e53e41a80db15bc8dc49950ab2098aaefad5): signed binary pair occupancy becomes the integer two-life count; no assertion that Zeckendorf words model all geometry.
- [July dyadic block rigidity and within-block profile](https://github.com/eliottcassidy2000/math/commit/2310613d467496ff1f587fafea097af72e0830c1): a plain scalar mass bound suppresses the distinction between the two profiles; the new convex recurrence gives their exact cost.
- Peer [independent branching-thinning convex-order theorem](https://github.com/eliottcassidy2000/math/commit/ee44476c1e444f028a8036ed95de6c23e7420e4a) sorts independent layers, whereas this game is adaptive and adversarial. We now have a complete two-state alternative that explicitly prices integer imbalance.

No improvement to any actual connected-layer polyhedral diameter bound is claimed. The next structural problem is whether three remaining lives admit a similarly convex frontier.
