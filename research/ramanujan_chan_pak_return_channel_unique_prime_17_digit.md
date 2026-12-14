# The two Hamilton-path channels hide an extra digit only at 17

Use the [strong-tournament parity trade](https://github.com/eliottcassidy2000/math/blob/fbdc82fb6d2e6e8f1d9cae055e3dc1607d4216fa/research/ramanujan_chan_pak_strong_tournament_path_parity_trade.md). Its even-minus-odd rise histogram is
```
D=(1-X)^d B_d(X),     B_d=(4X)^d+X(6(2+3X))^d.
```
Reduce exponents mod an odd prime p, so the observable is the signed difference of the p **multiplicity bins**. Write d=k(p−1)+r with 1≤r≤p−1. The largest common p-adic exponent of the resulting counts is
```
k+1 if p=17 and d≡79 mod 272,
k   otherwise.
```
The extra digit is true interference: neither the one-cover nor the return/two-cover channel vanishes an extra digit by itself there. The first case is 79 blocks, i.e. tournaments on 397 vertices. The leading order after normalization is 1 in the extra-digit case, not zero.

## Derivation

Set Y=1−X. In the integral p-clock ring Y^p=p Y U(Y), with U(0)=−1 mod p. Thus Y^d factors as p^k times Y^r U^k. Let s be the order at X=1 of B_d reduced mod p. At p=3 or 5 it is zero. For p≥7 it is zero unless (4/30)^d=−1 in F_p. If that equality holds, use the ratio of the two summands: up to a nonzero constant it is R(X)=X^(d−1)/(2+3X)^d. Its logarithmic derivative is
```
R'/R = (2(d−1)−3X)/(X(2+3X)).
```
At X=1 the denominator is a unit. If 2d≠5 mod p, the zero of B_d is simple; if 2d≡5 mod p, the numerator has a simple zero, and B_d has order exactly two since 2 is invertible. Hence s≤2.

If r+s<p, the normalized discrepancy already has a nonzero term of order r+s in F_p[Y]/(Y^p). If r=p−1 then d≡0 mod (p−1), so B_d(1)≡2 and there is no extra carry. The only remaining case is r=p−2 and s=2. The first congruence gives d≡−1 mod (p−1), so (4/30)^d=−1 becomes 30/4=−1, forcing p=17. There the second congruence is d≡11 mod 17, and together with d≡15 mod 16 it is exactly d≡79 mod 272.

To check the order after this carry, write B_d=b_0+b_1Y+Y² V(Y) with b_0,b_1 multiples of 17 and V(0) a unit. Dividing Y^(p−2)B_d by p leaves two terms of orders at least p−2, and Y U(Y)V(Y) of order one mod p. Multiplication by U^k is a unit, so the digit is genuinely visible. The same calculation shows why tracking only the valuation of the two channels separately would miss the extra digit and why its leading term needs the return-arc mark.

Exact cyclic convolutions checked 4,680 cases (odd primes through 43 and 1≤d≤360); the two extra digits in that range occur at depths 79 and 351, both at p=17. This is an integral local-gluing effect in a concrete tournament family, not an assertion about general Hamilton counts, a prime-wall bound, or an absolute shtuka.

## Leading unit and changing the seam mark

At d=79+272t, the leading Y coefficient after division by 17^(k+1) is (−1)^(k+1)·8 mod 17. Indeed, at the double zero B_d''(1)/2=30^d·3/10 mod 17, and 30^d≡4 because d≡−1 mod 16. That gives V(0)=8. The unit U(0)=−1 contributes k+1 times. Direct circular convolution gives leading coefficients 9 and 8 at d=79 and 351, respectively. The first digit and order alone do not record this alternating unit.

If the return arc is assigned a positive weight w rather than one, replace the seam multiplier X by X^w. For primes p not dividing w, the ratio's logarithmic derivative has numerator 2(d−w)−3wX, so the same budget calculation applies. One extra digit still forces p=17, but its depth is now the unique class d≡15 mod 16, d≡11w mod 17. Thus the prime 17 comes from comparing the two block factors at the seam, while its residue class of depths depends on how the seam is marked. The statement does not cover primes dividing w, for which higher-order Frobenius cancellation can enter.
