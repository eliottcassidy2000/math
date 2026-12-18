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
