# Two linked spectral reads recover the shear with a sharp polynomial margin

[Shannon's single-read rigidity](./shannon-riesel-unit-shear-spectral-rigidity-all-orders.md) is an exact cyclotomic result. One numerical value can come close to an unrelated spectral entry. Keeping **two linked frequencies**, j and 2j, instead gives a universal polynomial margin: for inequivalent unit shears, the first clock's pair at (1,2) is at distance at least C/n^4 from every pair at (j,2j) of the second clock. Here distance is the maximum difference of the two real adjacency eigenvalues. The n^(-4) order is sharp along arbitrarily large prime clocks.

This is a marked read: the second frequency must be twice the first in each pair. It does not claim that arbitrary unlinked spectral entries give the same guarantee.

## Recover two real coordinates from the two marks

Write c_k=cos(2 pi k/n). At frequency j the two coordinates are x=c_j,y=c_(jq). The adjacency eigenvalues at j and 2j give
```
S=x+y=lambda_j/2,
Q=x²+y²=(lambda_(2j)+4)/4,
P=xy=(S²-Q)/2.
```
Thus the unordered coordinates are roots of t²-St+P. If the two input eigenvalues change by at most epsilon, the coefficients satisfy |Delta S|<=epsilon/2 and |Delta P|<=9 epsilon/8; the latter uses |S|<=2 and |Delta Q|<=epsilon/4.

Set a=c_1 for the first clock, and let x',y' be the coordinates of the competitor. Evaluating its polynomial at a gives
```
|(a-x')(a-y')| <= |a Delta S|+|Delta P| <= 13 epsilon/8.
```
Distinct cosine values c_k have spacing at least 8/n²: replace indices by 0<=k<l<=floor(n/2), use 2 sin(pi(k+l)/n) sin(pi(l-k)/n), and apply sin z>=2z/pi on [0,pi/2] after reflection for the first sine. If neither competitor coordinate equals a, the displayed product is at least 64/n^4. If one equals a, compare sums and the other differs by at least 8/n² unless the two multisets coincide. Finally equality of multisets at a clock's marked unit pair implies j or jq' is congruent to ±1, so j is a unit and q' is the original shear up to sign and inversion. This also covers the antipodal twin: a zero first eigenvalue does not mask its second marked value. In particular epsilon<1/n^4 is amply sufficient for uniqueness.

## Sharpness comes from a square-sum tie

For all sufficiently large primes n, take original shear 8 and competitor shear 7/4 modulo n at frequency 4. Their coordinate pairs use the indices (1,8) and (4,7), whose sums of squares both equal 65. Therefore the quadratic terms in the cosine expansions at both j and 2j cancel. The fourth sums differ:
```
1^4+8^4 - 4^4-7^4 = 1440.
```
The linked observations thus differ by Theta(n^(-4)), by Taylor expansion with bounded sixth-order remainder. For primes n>67 these shears cannot be related by sign or inversion, as the possible equalities require n to divide one of 32−7,32+7,56−4,56+4. The 1440 here is the hard margin coefficient of a short equal-square-sum configuration, not a modular clock period.

The marks turn an algebraic equality question in cyclotomic sums into two coordinates of a real Gram-style moment problem. This makes the older square-sum and 1440 themes literal in the shear setting. It does not reconstruct the orientation of the original physical lanes or its embedding.

## Exact leading constant at prime order

The square-sum witness is not just one sharp-order example: at all sufficiently large primes it is the actual closest inequivalent linked comparison, up to reordering its cosine entries and changing exponent signs. If Delta_n is the minimum sup separation over the marked true frequency 1, all inequivalent competitors and all their frequencies, then
```
lim_(n→∞, n prime) n^4 Delta_n = 30720 pi^4.
```
The same witness gives the corresponding upper bound along all sufficiently large odd n coprime to seven.

For the proof compare any minimizer with the (1,8)/(4,7) witness, so epsilon=O(n^(-4)). If one competitor coordinate equals c_1, a nonequivalent pair costs Omega(n^(-2)) by the sum, so neither does. Each factor in |(c_1-x')(c_1-y')| is at least 8/n², and their product is O(n^(-4)); hence **each** competitor coordinate is O(n^(-2)) from c_1. Because 1−cos(2 pi k/n)>=8 k²/n² for 0<=k<=n/2, the principal nonnegative competitor indices r,s are bounded independently of n. The sum of coordinates gives the same bound for the true index q. A zero competitor index would make both indices zero (j=0), which cannot match the nonzero quadratic contribution of (1,q). Equal competitor indices at a sufficiently large prime force its shear to be ±1. For composite n, bounded nonzero r=s implies j has nontrivial annihilator if q'≠±1; this special case must be accounted for separately, so the exact minimizer statement here is restricted to primes. (The witness still supplies the same upper bound along odd n coprime to seven.)

For bounded indices, Taylor expansion forces 1+q²=r²+s² exactly for sufficiently large n. Order r<s. Neither r nor s is 1, and then q>s. The fourth-power discrepancy is exactly 2(r²−1)(s²−1). To minimize it with r≥2, use (q−s)(q+s)=r²−1. At r=2,3 the only parity-compatible factorizations give s=1. At r=4 the first valid solution is (q,s)=(8,7), giving fourth discrepancy 1440. At r=5 the only other possibility gives s=5, already excluded. At r>=6 and s>r the product is strictly larger. The minimum fourth discrepancy is therefore 1440, attained by just that pair of principal lane sets. The read at the doubled frequency supplies its coefficient 2(4 pi)^4·1440/24=30720 pi^4. Since only finitely many bounded quadruples can occur, the strict leading-term gap forces the stated exact minimizer for all sufficiently large primes.

### The first composite change: the 5-rung lowers the margin

For all sufficiently large odd n coprime to seven, the leading constant is **30720 pi^4 if 5 does not divide n, and 24576 pi^4 if 5 divides n**. The compactness and Taylor argument still applies. The only extra case is repeated nonzero competitor indices r=s, satisfying q²=2r²−1. Its first nontrivial solution is r=5, q=7 (check r=2,3,4), with fourth discrepancy 2(r²−1)²=1152. Later repeated pairs have larger discrepancy than 1440. At r=5 the competitor frequency is ±5, so equal coordinates with a nontrivial unit shear are possible exactly when 5 divides n, for sufficiently large odd n. Indeed, write n=5m; choose a unit q' congruent to 1 mod m but not ±1 mod n, among the five residues 1+km. At least four are units, and none of the admissible nontrivial ones is equivalent to 7 when m>8. This is a genuine composite competitor at frequency 5. At 5 not dividing n the equality of its two marked coordinates would force q'=±1. The factor 1,152 rather than 1,440 is therefore the exact first loss from an imprimitive comparison frequency.
