# The balanced cap's cospectral Hamilton gap grows factorially

Start from the [two balanced chord orientations](https://github.com/eliottcassidy2000/abstract-structures/blob/3e47704c84d60703f92b19dfeffee29a00c5c2d6/abstract-concepts/chorded-cap-balanced-fibers-cospectral-hamilton-gap.md). In each of the eight mod-7 projective directions choose w points, with their common internal tournament taken transitive. Use the same marked points in the two boards. Their adjacency spectra and cyclic-triangle counts agree, but their Hamilton counts H_−, H_+ satisfy

    log H_− = 7 w log w + O(w),
    log H_+ = 8 w log w + O(w),
    log(H_+/H_−) = w log w + O(w).

So the ambiguity is factorial, not just exponential. For boards on n=8w vertices the leading log-ratio is (n/8) log n. It occurs on an actual shared cap at radius O(sqrt(w)); the geometry is not a fixed 16-point illustration.

## The exact mechanism is a forced run

In the unswitched base tournament the infinity direction is a source. Its copies must occupy the first w path positions consecutively, because none can be entered from another direction. Their transitive order has exactly one Hamilton path. On the remaining 7w points, count direction words by at most 7^(7w) and multiply by (w!)^7 for possible independent labels. For the lower bound the finite Paley quotient has a directed 7-cycle (successive steps −1 in its determinant convention). Following that cycle w times yields (w!)^7 labelled paths after the forced infinity run.

After switching direction zero, the base 8-cycle (0,7,1,4,2,5,3,6,0) gives an unrestricted run of all eight directions, once per lap. This yields (w!)^8 paths. The upper bound 8^(8w)(w!)^8 again counts all words and all label assignments. Taking logarithms gives the sharp leading coefficients, and the witnesses do not require separate phase choices at different scales.

For both boards the adjacency matrix is A⊗J_w+I⊗B, where A is one of the cospectral quotient matrices and B is the same transitive internal matrix. Triangularizing A shows their characteristic polynomials agree. No directed triangle can use two points from one fiber (the external point sees both in the same direction); thus both triangle counts are exactly 14w³. All eight occupancies are w, so none of these measurements can detect the forced run.

## A genuinely common lattice sample

Take the small normalized rectangle [0.85,0.86]×[0.43,0.44]. It lies strictly inside the unit disk, in the first octant x>y, and beyond the straight chord from the axis tip to the diagonal. The latter has x+(sqrt(2)−1)y=1, and even the lower left corner of the rectangle has x+(sqrt(2)−1)y>1. The same inclusion holds for the rounded integer chord at all sufficiently large R.

For each of the eight nonzero mod-7 representatives (r,1) or (1,0), count primitive integer points in the rectangle dilated by R that lie in this fixed residue vector. Inclusion-exclusion for gcd=1 gives
     
    (10^(-4) R²/49) · Π_(p≠7)(1−p^(-2)) + O(R log R)

per representative. Indeed any common divisor coprime to 7 imposes a single coordinate class mod 7d; count it with main term proportional to R²/d² and O(R/d+1) error and then sum to O(R). Multiples of 7 cannot occur. The main coefficient is positive. Thus all eight fibers contain w physical points by R=O(sqrt(w)), using one chosen list of points for both orientations. The norm, arc, chord and sample are held fixed; only the named determinant switch changes. This is a Hamilton obstruction, not a claim about a prime-realized Collatz rail or an absolute shtuka.
