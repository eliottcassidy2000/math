# Three forbidden colors, both shores disconnected: a narrow all-width bracket

The [global palette theorem](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md) finds the connected winner. If both closed shores must disconnect, the same tree budget gives a different frontier. For exactly three forbidden colors, m≥4, K≥4, put w=floor((K−4)/2), v=ceil((K−4)/2), and T(n)=binom(n+m−1,m−1). The maximum M in this class satisfies

    (T(w)+1)T(v) ≤ M ≤ (T(w)+1)(T(v)+1).

In particular the ratio of these bounds tends to 1 at fixed m as K grows. At eight sites and four colors the bracket is 110–121; the unrestricted three-color-palette optimum is 160.

## A genuinely disconnected rectangle with two live shores

Using colors A,B,C among m≥4 and writing components by their lower corners, take these two components on each shore:

    left:  (K−1,1,0) at width 0;  (0,1,K−w−1) at width w
    right: (2,0,K−v−2) at width v; (0,K,0) at width 0.

The color matrix is [[A,B],[C,B]]. Each entry uses exactly K+1 on the designated lower coordinate sum. On the left, the pure right point forces B≥1; compatibility failure against the entire other right component is equivalent to A≥K−1 or C≥K−w−1. This uses the fact that against a fixed point the unique violating color cannot change across a unit-transfer-connected simplex. On the right, the analogous constraints require either B≥K, or both A≥2 and C≥K−v−2. Thus both shores are closed. Their displayed components cannot overlap or be adjacent: their signatures differ against an opposing point. All distinct forbidden colors occur.

Every left address is integrally independently readable. Indeed any additive function supported on the left vanishes on the whole B=0 face. The unit-transfer argument makes all non-B slopes constant and equal there, so the function depends only on B on the full simplex. For each value of B, choose an inventory with all remaining mass in a fourth color; none is in the left shore. This kills the function. Thus the left read rank is T(w)+1 over every field, and the integral read map is surjective by the saturated marginal presentation.

On the right the pure point has zero hidden read. The other component has two positive lower coordinates A,C, and vanishing on the two corresponding zero-coordinate faces forces a supported additive function to vanish identically, as in the connected palette proof. Its rank is T(v), integrally. This proves the lower bound by independent shores, not just a cardinality count.

## Upper bound

The global palette theorem bounds any both-disconnected pair by (T(a)+1)(T(b)+1) with a+b≤K−4. The sequence T(n)+1 is log-concave: the comparison of its two successive ratios, using T(n+1)/T(n)=1+(m−1)/(n+1), reduces to 1+(n+2)/T(n+1)−(n+1)/T(n)≥0, which follows from T(n)≥n+1. Thus the upper bound is attained as a bound at balanced a,b, giving the claimed interval. The gap in the bracket is just T(w)+1.

Unlike the unrestricted extremizer, this construction keeps each shore physically disconnected while leaving one off-main component with a nonzero hidden coordinate. It is a finite support result, not a prime-neighbor assertion.
