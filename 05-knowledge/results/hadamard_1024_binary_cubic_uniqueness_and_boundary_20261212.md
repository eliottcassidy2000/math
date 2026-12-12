# The 1024 cubic identity: the valuation fixes the exponent, and the residue rules out every higher rail

2026-12-12. For positive integers X,Y, the equation 2^(3X+1)=(3X+1)^Y+3·2^X has exactly (X,Y)=(3,3).

Write k=v_2(3X+1), b=(3X+1)/2^k. The odd right factor 2^(2X+1)−3 gives kY=X. Consequently X,k,Y are all odd (the valuation k is positive iff X odd). Now put B=4^k. The exact equation is b^Y=2B^Y−3, so b>B, and mod 8, b≡5 since Y is odd. If k≥3 then B≡0 mod 8 and b≥B+5. Bernoulli's inequality gives
```
2B^Y > b^Y ≥ B^Y(1+5Y/B),  so 5Y<B.
```
But 3kY+1=2^k b>2^k B and the integer lower bound b≥B+5 implies 3kY>2^k B. Together these imply 3k>5·2^k, impossible. At k=1, b≥5=B+1 yields Y<4. For Y=1 the claimed k is not the valuation of 3X+1=4, and Y=3 gives b=5 and the identity 5³+3=2·4³. Multiply by 2³ to recover 1024=1000+24.

## All coefficients: fixed-parameter finiteness, a low-rail classification

For a odd positive, d≥2 and c odd positive, consider 2^(dX+1)=(aX+1)^Y+c·2^X. Again X=kY with k=v_2(aX+1), and k,Y odd. The range 2^((d−1)X)≤c makes only finitely many X to check. Otherwise put B=2^((d−1)k); the equation b^Y=2B^Y−c gives b≥B+1. With delta=b−B, Bernoulli gives delta·Y<B, and akY=2^k b−1>2^k B. Thus 2^k·delta<ak; in particular 2^k<ak. This bounds k independently of d,c; then Y<B is an effective bound. If (d−1)X+1≥3, refine delta to the smallest positive integer congruent to −c−B mod 8, since raising an odd residue to an odd power is the identity mod 8.

For d=3,c=3 and odd a≤13, k≥3 is impossible from 5·2^k≥13k there. For k=1, Y is 1 or 3, yielding exactly (a,X,Y)=(9,1,1) and (3,3,3). This includes a second true low-rail identity 16=10+6. For the original a=3,d=3 with c positive odd allowed to change, the same finite search also gives a rising necessary scale: if a solution has k≥3, then the small-defect regime c<4^X is impossible because now 2^k≥3k for odd k≥5, and for k=3, b≥65 gives 3kY+1≥520, 58≤Y<64. Testing odd 59,61,63 gives 3kY+1 respectively 532,550,568. Only the last is divisible by 8 with quotient odd, giving b=71≥64+7 and violating 7Y<64. Thus any high-valuation solution with variable positive odd c must use c≥4^X.

## Prior work and interpretation

The repo's tower_equation scan found the first 1024 gap of 24 and compared it to the 24 labeled regular tournaments on five vertices. The new point is the two-sided obstruction, not a longer scan: 2-adic valuation aligns the exponents, an odd-residue read fixes the minimum displacement, and the real binomial slope then makes that displacement too expensive. It is not a claim about general Catalan-type equations.
