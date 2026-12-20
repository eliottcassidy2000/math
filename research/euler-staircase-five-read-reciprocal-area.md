# The fifth staircase read detects a squared reciprocal area

At a common bulk location, the [exact four-read adaptive optimum](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md) is 3/8+116/(15π²), in units W|λ|/m with W=2x/(π√(1−x²)). A fifth query raises this by at least

    (1/8) (1−128/(9π²))² = 0.02431… .

This gives a five-read slope at least 1.18286. Optimality at budget five is not claimed.

## The general cofactor rule

The signed inclusion coefficient on any set of names is det M_S, with M=2K−I. At fair time its first derivative is the rank-one derivative in the active block: M'=wwᵀ and w has only active entries. If the set has r active and s inactive names, each cofactor contributing to this derivative has r−1 active rows and columns and s inactive rows and columns, and is off-diagonal between the two types. Its determinant is zero unless r=s+1.

When r=s+1 and B is the (s+1)×s fair cross block, the derivative is

    (-1)^s det([w | B])².

Indeed, differentiate det([[t wwᵀ, B],[Bᵀ,0]]) at zero. On an orthogonal active basis with first vector w/||w|| (the zero vector case is trivial), the only differentiated entry is the first diagonal entry. Removing its row and column leaves an off-diagonal square block whose determinant is (-1)^s times the square of its reduced cross determinant. Including ||w||² gives the displayed formula. In local bulk units take w constant, B_(a,j)=(2/π)/(a−j), with harmless column signs. Thus the first new higher monomial after the 2A1I triple is the 3A2I quintuple, whose positive coefficient is C² times the squared oriented area determinant of two reciprocal columns with a leading all-ones column, C=4/π². The same rule applies at every fixed odd order.

## A fifth read on one branch of the optimal four-read tree

Use the four-separated opening at active sites 0,4. On disagreement read the middle active 2, then the separator next to the outlier. By reflection and simultaneous sign reversal it suffices to consider active signs (+,−,+) at (0,4,2), with first inactive read j=3. Before the fourth outcome the raw sign-density derivative is S=1+(16/3)C z, where z is the sign at 3. On z=−1 only, read the *other* inactive separator n=1. On all other branches retain the four-read strategy unchanged (with the reflected/complemented choice on symmetric branches).

The five-name score is S+yD, with y the fifth sign. The triples against n contribute −(16/9)C to D. The two reciprocal columns are (-1/3,1,−1) and (−1,1/3,1), whose augmented determinant is 32/9. Since the product of the first four signs is + on the extension branch, the quintuple contributes +(1024/81)C² to D. Both D>0 and S<0 there, and the increase in average absolute raw derivative is exactly

    max(|S|,|D|)−|S| = D+S = (1−(32/9)C)².

In the *uniform leaf sum* (not under the correlated fair experiment), the opening disagreement costs a factor 1/2 and the eligible first separator sign another factor 1/2; both third-sign branches have a symmetric extension. TV adds the remaining factor 1/2. This yields the stated gain. Uniformity of the first-order expansion follows from the bounded-size oscillator Taylor estimate exactly as at depth four. The improvement would vanish if the quintuple contribution were omitted on this branch.

This gives a concrete five-name comparison in the staircase experiment, not a consecutive-prime obstruction or a proof of Gilbreath.
