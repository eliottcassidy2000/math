# A three-digit repunit cannot be the third landing of an odd-prime aliquot fan

The [cross-driver fan reduction](https://github.com/eliottcassidy2000/math/blob/34c5f4ffc77d417fa4f50d8a5cf8fcd1f4ff0c8a/research/aliquot-cross-driver-common-fans-and-repunit-guard.md) sets the first two shared targets to 1 and S+1. At a third common target Z the same integer (Z−1)/S must be a repunit R_b(e)=1+b+...+b^(e−1) in every driver base. Here is a short prime-driver test that rules out e=3 as well as e=2 in every multi-arm odd-prime fan.

## Elementary factor argument

Suppose R_x(3)=R_y(n), with x>y≥2 and x a prime power. This argument covers odd n, odd y, or y=2. For odd y, x may also be even but R_x(3) is always odd, so n is odd. For y=2 and n even, the equation would give the square 2^n=x²+x+2 strictly between x² and (x+1)². In the stated cases write n=2d+1 with d≥2. Set Q=y^d. Subtract one:
```
x(x+1) = y · R_y(d) · (Q+1).
```
Except at (y,d)=(2,2), the left-hand side exceeds (Q+1)(Q+2): on the repunit side after subtracting one, the leading two terms are Q²+y^(2d−1) with y^(2d−1)≥3Q, and the remaining terms exceed 2. Hence **x>Q+1**. Also gcd(x,y)=1: if the prime underlying x divided y, the right side of R_x(3)−1=x(x+1)=y R_y(2d) would have exactly the valuation of y at that prime, since R_y(2d)≡1 modulo it. Then y would be divisible by x, contrary to y<x.

Now gcd(R_y(d),Q+1) divides 2, since Q−1=(y−1)R_y(d). If x is an odd prime power, it must therefore divide one factor in [R_y(d),Q+1], both smaller than x. If x is a power of two, y is odd. For odd d the first factor is odd, and again x would have to divide Q+1. For even d the factor Q+1 has valuation exactly one, so x/2 must divide R_y(d), but R_y(d)=(Q−1)/(y−1)<x/2. This exhausts prime-power x. The exceptional pair gives R_5(3)=R_2(5)=31, outside the odd-driver fan. The broader known odd-n classification, not restricted to prime-power x, is [Bo He's proof of the Yuan theorem](https://web.math.pmf.unizg.hr/glasnik/44.1/44%281%29-01.pdf), and includes the composite base 90. The elementary proof here is tailored to the native driver guard.

## Third-target height bill

In a fan on r≥2 distinct odd primes, every third-target exponent is now at least four. The lengths have common parity and are distinct, with the largest length on the smallest base b. Thus its length is at least 2r+2, or at least 2r+3 if the common parity is odd. In particular
```
Z ≥ 1 + S·R_b(2r+2).
```
For the three arms from the prime pairs (5,19),(7,17),(11,13), the second target is 25, but a third common target could not occur below 2,343,745. This is only a necessary bound.

The factor split is the native edge check, not a loose account of how many labels match. Compare [paired receipts that do not glue](aliquot-prime-core-pairwise-joins-do-not-glue.md), [the two-level Mersenne guard](aliquot-mersenne-receipts-and-collatz-square-seams.md), and [the side condition lost by taking a square shadow of a spill](collatz-first-spill-square-gap-and-opposite-rails.md).

**Later sharpening for the sum-24 example:** [a valuation closure](https://github.com/eliottcassidy2000/abstract-structures/blob/effc2a8b86302e7224113517f6baa95201766336/abstract-concepts/aliquot-24-fan-no-third-landing-valuation-closure.md) rules out a third landing for all eight orientations. The elementary length bound above still applies to general odd-prime fans.
