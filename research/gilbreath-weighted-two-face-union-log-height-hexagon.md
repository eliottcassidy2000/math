# The two-face union has the same hexagonal constant at true log height

The [exact equal-exponent cap](https://github.com/eliottcassidy2000/math/blob/a3f2edb9489cb149f575951011619f1f02d034a8/research/gilbreath-two-face-union-sharp-cyclic-hexagon.md) uses x+y≤N. At a true multiplicative cap the exponent domain is instead a weighted triangle
```
S_L = {(x,y)≥0 integral : a x + b y ≤ L}.
```
For fixed a,b>0, the minimum joint homomorphic image size for the bit xy=0 is
```
3L²/(4ab) + O_{a,b}(L).
```
An odd cyclic image attains the upper bound. In particular for fixed distinct pinned primes p,q and a multiplicative cap X above the known baseline, take a=log p, b=log q, L=log X. The leading cost is 3(log X)²/(4 log p log q) even if extra supported primes are left unmarked: they may be killed by the character, and the lower bound already holds when their excess is zero.

## Lower bound

Write H_R for the centrally symmetric hexagon |u|,|v|,|u+v|≤R and measure a displacement (i,j) as (a i,b j). Any nonzero displacement in H_(L−max(a,b)) joins an axis point of S_L to an interior point, possibly after reversing the direction. For i,j of the same nonzero sign, use the origin. For i>0>j, use (0,−j+1) and (i,1): the larger weighted height is max(a i,b|j|)+b. If one coordinate does not change, put that coordinate equal to one, paying at most max(a,b). Reversing the displacement covers the remaining signs. Thus such a displacement cannot be in the report kernel.

Use all (i,j)∈Z² whose scaled coordinates lie in (1/2)H_(L−max(a,b)). Any two differences lie in the forbidden hexagon. All their reports are distinct, though the test points themselves need not be inside S_L. The area of H_R is 3R². Counting rectangular mesh cells gives 3(L−max(a,b))²/(4ab)+O_{a,b}(L): the difference between the count times cell area and the hexagon area is supported in a boundary strip of bounded thickness. This proves the bound for any joint image, cyclic or not.

## Upper bound with an odd cyclic quotient

Every forbidden displacement of the weighted triangle lies in H_L, because each coordinate and the signed total are differences of endpoint values between 0 and L. Choose a constant C depending only on a,b and put R=L+C. In scaled coordinates start from basis V₀=(R,−R/2), W₀=(R/2,R/2). Round to integral unscaled vectors as follows:
* choose W_x nearest R/(2a), and V_x=2W_x+1;
* choose V_y even nearest −R/(2b), and W_y odd nearest R/(2b).

In scaled coordinates these perturb each basis column by O_{a,b}(1). Their unscaled determinant is 3R²/(4ab)+O_{a,b}(R); it is odd because V_x and W_y are odd and V_y is even. Also gcd(V_x,W_x)=1, so the first Smith factor is one and the quotient is cyclic.

To see that no nonzero kernel vector enters H_L, the inverse of the unperturbed scaled basis has row forms (2u−2v)/(3R) and (2u+4v)/(3R). Their maximum absolute values on H_L are at most 4L/(3R). Rounding perturbs this inverse by O_{a,b}(R^(−2)), so for large L any kernel vector in H_L would have both integer basis coefficients in {−1,0,1}. Every nonzero choice in that set has unperturbed hexagonal norm at least R: the possibilities up to sign are V₀,W₀,V₀−W₀,V₀+W₀. Rounding perturbs those norms by a bounded amount. Choose C larger than that bound; all candidates then lie outside H_L. The quotient report is valid, with the output bit testing membership in the reported set of axis points.

Finally, every odd character order has unrestricted supported Kummer rows by the [odd-order radical argument](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md). Hence an auxiliary prime realizes the cyclic report, killing any unmarked factors. This is a worst-case report-alphabet result for a log-height cap, not a prime-gap estimate or a bound on the size of the selecting auxiliary prime.
