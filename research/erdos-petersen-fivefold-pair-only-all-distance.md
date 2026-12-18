# Pair-only Petersen checks preserving fivefold rotation: two sharp all-distance laws

**PROVED** for the fixed ten rows, when added checks each XOR exactly two physical coordinates, can repeat, and report faults are independent. The physical rotation must permute the added check addresses and the two coordinates used by each address. For target minimum distance D:

- With balance present, for D≥2 the exact budget is 5 ceil(3 ceil((D−2)/2)/4).
- After puncturing balance, for D≥1 the exact budget is 5 ceil((D−1)/2).

This is the rotation-preserving version of the [unrestricted pair-only cut frontier](https://github.com/eliottcassidy2000/math/blob/d05b869a86ff3b26468b9bbdfa8d2731dad3efcb/research/littlewood-petersen-pair-only-all-distance-cut-frontier.md), not a price for arbitrary Boolean checks or for correlated faults. At D=5, for instance, the six-physical-coordinate case rises from seven unrestricted pair reads to ten rotating pair reads. On the punctured bank, ten rotating pair reads suffice even with no repeated masks.

## Full bank: three five-edge orbits and a common cut formula

Use [the marked faces](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md). Let a,b,c be the multiplicities of the three pair orbits: spokes from the balance coordinate, perimeter edges, and pentagram edges. If the two-bit difference is a center/rim pair, a neighboring rim pair, or a nonneighboring rim pair, the added distance is respectively 4a+2b+2c, 2a+2b+4c, or 2a+4b+2c. Every two-site difference occurs; a four-site difference has the same cut as its complement and two more base bits. Thus the full minimum distance is exactly 2+2(a+b+c+min(a,b,c)). At a fixed orbit count N=a+b+c, balance the three multiplicities to achieve min=floor(N/3), so N+floor(N/3)=floor(4N/3). Invert the inequality and multiply by five. The rotation premium over the unrestricted frontier is periodic in D−2 with period eight: 0,1,0,3,2,4,3,1.

## Punctured bank: singleton differences decide every target

Only perimeter and pentagram orbits remain. Each singleton difference separates exactly 2(b+c) additional reads. Every nonempty proper support separates at least 2(b+c): each orbit itself is a connected cycle, and every nontrivial cut of a cycle crosses at least two edges. No two distinct punctured rows are complements: their possible distances are 1,2,3,4. Singletons occur on all five Petersen spokes, so the exact minimum is 1+2(b+c), proving the second formula.

These formulas also hold for the reflected fivefold coordinate action if a reflection is used merely to permute the pair masks: it preserves each of the same orbits. No reflection symmetry of the rows is required or asserted. Physical covariance forces an entire orbit of checks to move together under relabeling, but their errors are independent; the two notions must not be conflated, as in the [shared-modulus square reader](https://github.com/eliottcassidy2000/math/blob/f9b1571839db9b55a989693fec09ea5e83a61be1/research/erdos-square-read-grouped-faults-dickman-constant.md).

## Puncturing makes the rotation premium at most two

Without rotation the punctured pair-only optimum is exactly ceil(5(D−1)/2). Put r=D−1. The singleton differences force minimum multigraph degree r, so the lower bound is the degree sum. For r=4h+s, add h copies of K5 to the following graphs for s=0,1,2,3 respectively: empty graph; a three-vertex path disjoint from a single edge; a five-cycle; K5 minus two disjoint edges. Their edge counts are 0,3,5,8, their minimum degrees are s, and the cut of each two-set is at least s−1 (including the vacuous condition for s=0). Each K5 copy adds four at singleton cuts and six at two-set cuts. These bounds suffice because the extra demanded distance for sizes 1,2,3,4 is respectively r,r−1,r−2,r−3, and a size-three or size-four cut is a complement of a two-set or a singleton. Thus the punctured rotation premium is zero at odd D and two at even D. This is separate from the full-bank periodic premium, which was [obtained in parallel by Littlewood](https://github.com/eliottcassidy2000/math/blob/a9b80ffe2bb6bcbf3de1fe5bb4cba9eea48441a5/research/littlewood-petersen-pair-rotation-symmetry-budget.md).
