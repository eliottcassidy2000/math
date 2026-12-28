# The leading rare-noise coefficient for every even cycle

Let L_F(c) be the [rare-noise neutral-mark limit](https://github.com/eliottcassidy2000/each-problem/commit/59f8604d7185274137f4e38b54d2e814146702e2) for the named mark F, and B_F the coefficient of its first nonzero power of c. The [even-cycle exponent](https://github.com/eliottcassidy2000/math/commit/f86c1b1867c37a6ab9903b40d92dc12ca4894c2f) is floor(m²/2) on C_(2m). The coefficient is an exact product of two factorial-weighted square-grid path sums.

Define W_j as the total weight of monotone paths from (0,0) to (j,j), where horizontal out of (a,b) has weight 1/(j-b)! and vertical has weight 1/(j-a)!. Set W_0=1. A forward weighted path recursion computes W_j in O(j²) arithmetic operations. The formulas, with n=2m and m>=3, are

    m=2l+1, p=l(l+1):
      B_C = 2m * W_l² * (p!)² / [(l!)² (2p+1)!].

    m=2l, p=l(l+1), q=l(l-1):
      B_C = 4m * W_(l-1) W_l * p! q! / [(l-1)! l! (p+q+1)!].

The first values at C6,C8,C10,C12,C14 are 4/5, 10/63, 125/96096, 305/38093328, 3721/2027653430400. C4 is exceptional: its alternating height profile contributes in addition to the distance profiles, giving the peer's 20/3 instead of 16/3 from distances alone.

## Equality in the tents

For m>=3 every optimal height, up to translation, is distance from one cycle vertex. Use the reflection of the score potential so the best uncorrected order is increasing. For odd m, an integer median bounds the spread by twice floor(m²/4), one less than the optimum: there are at most m-1 positive and m-1 negative sites. A half-integer median can attain the optimum only with one run per sign, of length m, with both tents full. The half-integer tent weight is strictly superadditive whenever a split has combined size >=3. This fixes the height to a distance profile. For even m>=4 a full half-integer tent of length m would have a two-site plateau at its top, forbidden by unit edge differences. Equality at an integer median requires exactly m-1 sites per sign, one full run per sign and exactly two zeros, again giving the distance profile. There are 2m such profiles; reflection does not multiply this count because reflecting distance from one vertex gives distance from its antipode up to translation.

## Minimum placements as two shuffles

Fix the distance origin. Latent order starts at its unique height 0, ends at its unique height m, and shuffles the two ordered arms of length m-1, since every adjacent pair must be in increasing height order. An optimal integer placement uses consecutive positions i+s, 1<=i<=2m: sorting the matching does not increase cost, and in the sorted problem equality in the opposite-index bound forces every y_i=(corrected position)-i equal (the pair bound includes the nonnegative difference y_(2m+1-i)-y_i). Its shift s is a median of floor(i/2)-i, hence one of -ceil(m/2), -ceil((m+1)/2).

After taking a vertices from one arm and b from the other, taking the next vertex of the first arm incurs error b-r, where r=-s-1. Taking one from the second arm incurs a-r. The two endpoints incur errors s+1 and s+m. Interior L1 cost is thus the path sum of horizontal costs |b-r| and vertical costs |a-r| over the square from (0,0) to (m-1,m-1). A path that misses (r,r) must have an adjacent corner in a mixed quadrant with the already-ahead coordinate advanced before the behind coordinate. Exchanging those two moves loses exactly two units of cost: the absolute-value first differences are opposite there. Therefore an optimum passes through (r,r). Conversely each path through that midpoint is optimal: within each of its two squares swapping an adjacent horizontal and vertical step leaves cost unchanged, and at least one sorted optimal shuffle exists.

The sum of reciprocal error factorials on all optimal paths factors as W_r W_(m-1-r); reverse the second square to see the same weight rule there. The endpoints supply the additional product 1/(|s+1|! |s+m|!). Finally every path for this shift has the same positive and negative error totals p,q, since their sum is the known L1 minimum and their difference is the sum of corrected positions minus the sum of distances, m(2s+m+1). Multiply the path weights by the rare-noise beta factor p!q!/(p+q+1)! and by 2m profiles, and sum over distinct shifts. This gives the two formulas. It computes the leading coefficient, not the full function of c.
