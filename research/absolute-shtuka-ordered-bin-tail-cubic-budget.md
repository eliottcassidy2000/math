# The ordered-bin winner tail has a cubic precision budget

For the [ordered-bin Gaussian winner construction](./absolute-shtuka-pairwise-gaussian-many-bin-winner-0986.md), suppose a rational prefix ends with last width a and total width A. Its earlier terms are frozen. Let V(a,A) be the supremum of the remaining objective contribution over all finite rational continuations, including the option to stop. If aA>=1, then
```
1/A - 1/(3 A^3) - 1/A^5 <= V(a,A)
 <= 1/A - (1-a/A-A^-2)_+^3/(3 A^3).
```
The upper bound does not require aA>=1. In the thin-last-bin regime aA bounded and at least one, the deficit from the crude telescoping cap 1/A is exactly 1/(3 A³)+O(A^-5). The result applies to this construction, not to arbitrary joint score laws.

## One bin has an exact deficit

Append width b and set B=A+b, p=b/B, alpha=a/A. The objective term when leaving (a,A) is a b/[b+aAB]. Its difference from the telescoping increment 1/A-1/B is
```
D(a,A;b) = b²/[AB(b+aAB)] = A^-3 p²/(alpha+p/A²).
```
The deficit when stopping is 1/[A(1+aA)]. Thus total deficit is the sum of the step deficits and the stopping deficit. In particular no continuation exceeds 1/A, regardless of legality.

## A cubic potential valid on every extension

Fix the *initial* A=A0 of the tail and set delta=A0^-2. At any later state with total width A and proportion alpha define
```
P(a,A) = (1-alpha-delta)_+^3/(3 A³).
```
If u=1-alpha-delta<=0, the proposed one-step charge P(a,A)-P(b,B) is nonpositive. Otherwise write v=(1-p)(1-p-delta)_+. Then 3 A³ P(a,A)=u³ and 3 A³ P(b,B)=v³. If u>v, convexity gives (u³-v³)/3 <= u²(u-v)<=u-v, since u<=1. Also v>=(1-p)(1-p-delta), so u-v<=2p-alpha-delta*p-p². Complete the square with h=alpha+delta*p>0:
```
p²/(alpha+p/A²) >= p²/h >= 2p-h.
```
This bounds the positive potential drop by the exact step deficit even if a subsequent bin is extremely wide or very thin. The stopping deficit is A^-3/(alpha+A^-2); when u>0 this exceeds A^-3, hence it covers the final potential. Summing proves the upper bound.

## An explicit constructive tail

If aA>=1, repeatedly append b=1/A0 with A0 fixed at the initial total width. The first transition is legal by assumption; every subsequent transition is legal because b times the new total width is at least one. Its first step deficit is at most b²/(a A0^4)<=A0^-5. For any later step starting at B>=A0+b, the old width is b, and the deficit is at most b/[B²(B+b)²]<=b/B^4. Summing at right endpoints B=A0+kb (k>=1) bounds those deficits by the integral from A0 to infinity of t^-4, namely 1/(3 A0³). The stopping deficit tends to zero, giving the lower bound through finite rational tails.

A finite profile is never a local terminal optimum under appending: even without aA>=1, take any sufficiently large b. With x=aA, the gain over stopping has sign equal to that of (1+2x)b²+xAb-x²; sufficiently large b makes this positive and is legal. This is a statement about extending, not necessarily reoptimizing, the prefix.

For [Euler's 64-bin witness](https://github.com/eliottcassidy2000/math/blob/071d695ecf2826cf34aed4734bbda4f38da26b85/research/absolute-shtuka-pairwise-gaussian-winner-64-bin-lower-09883.md), A=105.13848 and a=45.53647. The two formulas give a gain over stopping greater than 0.000001699 and less than 0.000001935 with those 64 widths fixed, by substitution of these rational values. So more bins alone cannot buy a substantial improvement there. Changing the early widths, or changing the covariance construction, is a different search.
