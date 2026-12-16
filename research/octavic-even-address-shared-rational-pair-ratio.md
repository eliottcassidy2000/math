# The two octavic reciprocal pairs admit the same rational ratios

Extend the [sharp single-pair theorem](https://github.com/eliottcassidy2000/math/blob/25c0a1b8b13f4f1fe85ebd271b00245086e7b250/research/octavic-even-address-sharp-rational-pair-power-depth.md) in the even rational return family. In the named minimal marked dyadic completion K, for a fixed exponent 2^s the two rational-unit sets
```
{r : X^4/r is a 2^s-th power in K}
{r : Y^4/r is a 2^s-th power in K}
```
are **equal**, for every choice of reciprocal lifts. In particular the maximal single-pair depth is realized for both reciprocal pairs by the very same rational ratio. This is local and does not impose the remaining cross-pair coefficient relation or global field constraints.

Use A=2/W, A+W=β, X+X^(-1)=A−2 and Y+Y^(-1)=W−2. Normalize v so v(2)=4, v(A)=v(W)=2. For β≡2 mod 4, the single-pair depth bound is s≤2 and X^4/Y^4 is visibly a fourth power, so the sets are equal; above that depth both are empty. For β=4 both numerators equal −1. It remains to take β≡0 mod 4 and m=v_2(β−4)<∞, with m≥2.

## A common fourth-power class at precision 2^m

Here v(β)≥8 (allow v(0)=∞), so A−W=2A−β has valuation 6. The two identities
```
(X−Y)(X−Y^(-1)) = X(A−W)
(Y−Y^(-1))^2 = W(W−4)
```
give v(X−Y)+v(X−Y^(-1))=6 and v(Y−Y^(-1))=2. One of the two distances must be exactly 2 and the other exactly 4: if unequal the smaller equals 2 by ultrametricity, and if equal they would both be 3, which contradicts the valuation of their difference.

Choose the reciprocal Y lift for which v(X−Y)=4. Then v(X+Y)≥4, since X+Y=2Y+(X−Y). Hence
```
v(A X² − W Y²)
 = v((A−W)X² + W(X²−Y²)) = 6,
```
as the second summand has valuation at least 10. The already established identities X⁴+1=(β−4)A X² and Y⁴+1=(β−4)W Y² give
```
v(X⁴/Y⁴ − 1) = 4m+6.
```
If the other reciprocal Y was marked, replacing Y by its inverse multiplies this quotient by Y⁸. In either lift v(Y⁴+1)=4m+2 and v(Y⁴−1)=4, so v(Y⁸−1)=4m+6. The valuation of the quotient minus one is therefore at least 4m+6 for all marked choices. Inverting X is handled by the same identity with X⁸.

Above depth 4, squaring on principal units is a bijection U_j→U_(j+4) for j≥5 (solve 2z+z²=w by contraction). Thus any quotient in U_(4m+6) is a 2^m-th power, even with a root in U_6. Since the ratio of the two numerators is a 2^m-th power, a rational unit r succeeds for one reciprocal pair at any s≤m exactly when it succeeds for the other. The proved upper depth m excludes all larger s for both. At β=12 or 20, for example, no separate rational-unit tuning is required to achieve the local optimum on the two reciprocal pairs.

The surviving obstacle to a full four-coordinate statement is not separate rational ratio availability within these two pairs, but whatever cross-pair equalities the original coefficient package requires. No new Lean claim is made here.
