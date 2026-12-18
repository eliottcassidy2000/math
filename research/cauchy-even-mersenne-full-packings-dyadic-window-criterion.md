# Even Mersenne clocks: full packings and an exact window criterion

Let m≥4 be even, N=2^m−1 and k=N/3. In the unit doubling clock on Z/N, pack the three-term progressions whose steps are powers of two. In contrast with the [odd-clock rainbow regime](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md), a maximum packing **covers every pair in the clock**. There are at least N+3 such packings: N with a consecutive interval of selected sites in one marked layer and three with period three. The exact criterion below characterizes all of them given the selected sites of just one layer. At m=4 it gives 48 packings, including 45 aperiodic ones.

## Single-layer criterion

Use endpoint coordinates G_i(s)=F_i(s−2^i) for each midpoint indicator. With shift T, a full packing needs

    G_(i−1) = 1 − (I+T^(2^i)) G_i.

Start at G_(m−1)=1_S and let 1≤r<m count steps backward. Write L=2^r, D=2^(m−r) and

    W_r(s) = Σ_(j=0)^(L−1) 1_S(s+jD).

Then the reconstructed layer is

    G_(m−1−r)(s) = [1−(−2)^r]/3 + (−1)^r W_r(s).

The formula comes from distributing the recurrence: all subset sums of the r consecutive large step sizes are exactly jD for 0≤j<L. At r=m the product is I+J and the iterate differs from the input by the constant |S|−k. Thus the candidate closes if and only if |S|=k. At every intermediate r the reconstructed values are binary if and only if

    floor(L/3) ≤ W_r(s) ≤ ceil(L/3)   for every s.

These conditions are both necessary and sufficient. In particular this is a test on actual physical sites, not only on the counts of the various step sizes.

## Two different full-pack families

For a consecutive interval S of length k, translate the question and count the L sample sites in a k-site interval. On the circle the sample sites s+jD have L−1 consecutive gaps of D and one gap of D−1. Put c=floor(L/3). Since k≥cD and no gap exceeds D, every interval of k sites contains at least c sample sites. It cannot contain c+2: their first and last sites would be separated by at least (c+1)D−1, while a k-site interval spans only k−1 and k<(c+1)D. This proves the window bounds at every layer. The N different intervals carry no nonidentity translation preserving the marked layer.

For the periodic family take S to be one residue class modulo three. Each of the strides D is a unit modulo three, so among L successive samples the residue-class counts are floor(L/3) or ceil(L/3). These three seeds are distinct from the intervals for m≥4. Every resulting packing is full and consequently maximum by the pair count.

## Exact 15-site census

At m=4 enumerate the C(15,5)=3003 seeds and test the three window families. The cyclic gap types of the survivors, up to translation but **not** reflection, are

    (1,1,1,1,11)   (1,1,1,3,9)   (1,1,1,9,3)   (3,3,3,3,3).

Their translation orbit sizes are 15,15,15,3, giving 48. The middle two are neither periodic nor single intervals, so the general N+3 construction is not exhaustive. A separate direct recurrence replay confirmed both constructive families for every even m from 4 through 18.

## Archive connections and scope

* The [odd Mersenne clearance and endpoint construction](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md) has an invertible return 2I+J. Here the return constrains only the total; keeping all the intermediate inequalities replaces the lost inverse.
* The [binary affine read archive](https://github.com/eliottcassidy2000/math/blob/f283a40b4c9acbd3ac1cb59c507b71f690bc4b40/05-knowledge/results/binary_affine_read_smith_quadratic_carry_obstruction_erdos_20261211.md) separates a signed arithmetic lift from actual admissibility. Here the gap is visible directly as the interval capacity at intermediate layers, not as a Smith factor.
* The [local-update/global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) singles out local and global support constraints. The terminal size equation is global, while the r-window tests can reject an input with exactly the correct terminal size. This is a clock-packing result and does not assert a prime or Collatz crossing.

## One movable endpoint: exactly the odd-position binary submasks

This evaluates the criterion above on an all-length family that is larger than the interval examples. Fix the k−1 consecutive sites −k+1,…,−1 and place the remaining selected site at q, 0≤q≤2k. Exactly the submasks of 2k are admitted: in zero-indexed binary positions, q has no bit in any even position. The resulting family and its translates, together with the period-three family, give

    N(2^(m/2)−1)+3

distinct perfect packings. This exhausts the 15-site case, but not the 63-site board: the family has 444 there, while [the exact 63-site census](https://github.com/eliottcassidy2000/abstract-structures/blob/e1e0d3c782f635cb9869b9c137a01cb7654b7cbe/concepts/local-update-global-read/even-mersenne-perfect-packings-balanced-windows.md) has 22,965.

### Window calculation

Begin with the interval S0=[−k+1,0] and replace its endpoint 0 by q. The case q=0 is immediate. Fix r, use L,D as above, let L=3c+u for u∈{1,2}, and write k=cD+β with β=(uD−1)/3 between 1 and D−1. A length-L window containing q is represented as q+tD, where t ranges over a consecutive integer interval of length L containing 0. The only lifts of S0 it can meet are [−k+1,0] and [N−k+1,N]: its smallest possible site is strictly above −N and its largest strictly below 2N−k+1.

Write q=aD+b, 0≤b<D. For b=0, the two integer t-bands hit by S0 are [−a−c,−a] and [L−a−c,L−a−1]. They repeat the same c positions modulo L, with one extra t=−a marking the physical endpoint 0. Thus every window containing 0 (apply this calculation with q=0) is high, and no lower-bound failure can result from removing it. For b=0 every high window containing q also contains 0, so addition cannot violate the upper bound.

For 1≤b≤D−1 the two upper ends are −a−1 and L−a−1. Their lower ends are −a−c+ceil((1−β−b)/D) and L−a−c+ceil((−β−b)/D). If b≤D−β−1, the two bands repeat exactly c sites modulo L, and every such window is low. If b=D−β, the second band adds the extra t*=L−a−c−1. The bound q≤2k gives 0≤t*≤L−1: for u=1, a=2c is impossible at this b; for u=2, a≤2c+1. Hence a window containing t=0 and ending at t* is high. For b>D−β both bands give c+1 sites in every window.

It remains to ensure a high window in these last two cases can avoid 0. Unless b=D−1, no t can represent 0 (neither 0 nor N is congruent to q modulo D). At b=D−1 the only possible 0 is t0=L−a−1. In the boundary case with c≥1 the window ending at t* ends before t0. In the strictly larger case with c≥1, t0≥c≥1, and one can use any window ending at 0. For c=0 necessarily r=1; then D≥8, b=D−1 is strictly above the boundary and q≤2k forces a=0. The window t=−1,0 avoids t0=1 and is high. This proves the exact per-layer condition b≤D−β−1.

Since m is even, for r odd the condition is q mod D ≤ floor(D/3), and for r even it is q mod D ≤ floor(2D/3). As odd exponents j=m−r range over 1,3,…,m−1, floor(2^j/3)<2^(j−1) forces bit j−1 of q to vanish. Conversely the largest remainder below either type of bound obtainable from only odd-position bits is exactly that bound. The allowed q are therefore exactly the submasks of 2k.

The extreme q=0,2k describe consecutive k-runs. Every interior allowed q is even and lies between 2 and 2k−2, so the seed has one isolated site and a unique k−1 run. Different starts and interior q give different seeds, and the residue-class seeds contain no adjacent sites. The packing is determined by the seed. Direct binary recurrence replay for every q at m=4,6,8,10 gave, respectively, 4,8,16,32 admissible placements among 11,43,171,683.
