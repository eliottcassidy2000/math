# The neutral-flip residual has an exact second fluctuation scale

2026-12-25. Extends [joint star-Walsh CLT](https://github.com/eliottcassidy2000/math/commit/08cccb1f61ceef17c66e7b524528e0babfa15a2e) and [overlap covariance theorem](https://github.com/eliottcassidy2000/each-problem/commit/05d563ad707f7efc25a161fa95e55614fa67385e). This identifies the second variance scale after removing the *entire* star projection, not only score-square.

For the labelled uniform n-tournament let N count physical score-neutral flips, and P be its projection onto the nonconstant single-star Walsh space. Then, with V=(2/sqrt3-1)/pi,
    Var(N)=V n²+n^(3/2)/(2 sqrt(pi))+O(n),
    Var(P)=V n²+O(n),
    Var(N-EN-P)=n^(3/2)/(2 sqrt(pi))+O(n).
Thus the remaining fluctuation has standard-deviation scale n^(3/4). No second-stage Gaussian distribution is asserted.

## Sharpen the overlap estimate
Use Bennett's exact covariance decomposition with p_n=4^-(n-2) binom(2n-4,n-2). Its diagonal term M p_n(1-p_n)=n^(3/2)/(2 sqrt(pi))+O(n); its disjoint-pair total is O(n) by the explicit covariance. For two overlapping test pairs, condition on their three internal arcs. The conditional coincidence probability is P(Y-X=a,Z-X=b), where X,Y,Z are independent Bin(n-3,1/2) and a,b are bounded integers.

A uniform two-dimensional local estimate is
    P(Y-X=a,Z-X=b)=2/(pi sqrt3 (n-3))+O(n^-2).
Here is a direct Fourier verification giving the needed order, rather than merely the leading local limit. For m=n-3 the joint characteristic function of the two centered differences is [cos(t/2) cos(u/2) cos((t+u)/2)]^m. Integrate against exp(-i(at+bu)) on [-pi,pi]^2. Its absolute value is bounded away from 1 off any neighborhood of (0,0), since both first factors must have modulus 1 at a peak. In a small neighborhood,
    log product cos = -(t²+u²+(t+u)²)/8 + O((|t|+|u|)^4).
Use the symmetric integral to replace the exp factor by cos(at+bu)=1+O(t²+u²). Set t=T/sqrt(m),u=U/sqrt(m); Gaussian tails dominate the fourth-order error. For example truncate at |T|+|U|<=m^(1/12), where the remainder in the exponential is O((|T|+|U|)^4/m), and outside use the Gaussian bound from a smaller fixed neighborhood. The leading Gaussian integral is 2/(pi sqrt3 m); the relative error is O(1/m), uniformly for the finite possible shifts. Thus the shared covariance equals (2/sqrt3-1)/(pi n)+O(n^-2). Its total multiplicity n(n-1)(n-2) gives V n²+O(n); combine the three terms.

## Uniform summation of the exact star spectrum
Let m=n-2. From the prior proof the star degree 2l variance is
    A_l = n binom(m+1,2l) a_l² p_n² [binom(m,l)/binom(2m,2l)]²,
where a_1=n-4 and a_l=n-1-2l for l>=2 (l<=floor((m+1)/2)). The identity
    binom(m,l)/binom(2m,2l)
       = (2l-1)!! / product_{j=0}^{l-1}(2m-2j-1)
makes the ratio to the earlier limiting coefficient transparent:
    binom(m+1,2l) [binom(m,l)/binom(2m,2l)]²
     = [binom(2l,l)/16^l] * product_{j=0}^{l-1} [4(m+1-2j)(m-2j)/(2m-2j-1)²].
For m>=4 each product factor is bounded above by (2(m+1)/(2m-1))²=1+O(1/m), since (m+1-2j)/(2m-2j-1) is nonincreasing in j. The product over l<=m/2+1 is therefore bounded by an absolute constant. Also p_n²=1/(pi m)(1+O(1/m)), and a_l/n<=1. We obtain the uniform domination
    A_l/n² <= C binom(2l,l)/16^l <= C 4^-l.

For l<=m^(1/4), expanding the product factors gives relative error O((l+1)²/m) with respect to 1: each factor differs from 1 by O((j+1)/m), and the sum is O(l²/m)=o(1). The same bound covers (a_l/n)² and p_n² n. Consequently
    |A_l/n² - binom(2l,l)/(pi 16^l)|
       <= C [(l+1)²/m] binom(2l,l)/16^l.
Sum this bound up to m^(1/4), with exponentially small tails by the uniform geometric domination. This gives Var(P)/n²=V+O(1/n), as claimed. Orthogonality of the projection then yields the exact residual variance by subtraction.

## What is and is not resolved
The leading order n fluctuation is the Gaussian even-star series; the n^(3/4) residual comes from an equality-contact variance at the scale of the mean number of contacts, after all degree-star modes are removed. This is reminiscent of a degenerate local U-statistic/occupancy count. To prove a second-stage limit would need a separate moment ledger for supports touching multiple centers whose degree grows with n (fixed-degree star asymptotics alone cannot do it). The residual is uncorrelated with the entire star field exactly, not asserted independent. The same result transfers to ordinary class measures by the exponential exceptional-event estimate; no unweighted Hamilton-extremal claim.