# Which bit repairs the chorded circle on a sevenfold page?

In the [chorded wedge](https://github.com/eliottcassidy2000/math/blob/eb08b610c5161c4c71396faf854f9929b1acf3b2/research/hardy-chorded-circle-wedge-prime-sevenfold-seam.md), the observer keeps the layer S=x+y and the oriented product residue r=xy mod M. The true circle side is S²−2xy≤R²; coordinates are folded to x≥y and taken strictly within the positive R×R box. Write M=4R±1.

## The exact one-bit repair for M=7p

For squarefree M, each prime factor gives the unordered roots of z²−Sz+r. At a prime where the roots coincide there is no pairing choice. If t primes have distinct roots there are exactly 2^(t−1) unordered CRT pairs in the residue chart for t≥1, otherwise one. This follows by choosing one root at every prime and identifying simultaneous reversal. The folded integer box can only discard candidates, not create new ones. Because each coordinate is less than M, lifting a chosen pair to the box is unique if it exists.

In particular, for M=7p with p≠7 prime, at most one bit is needed. When both root pairs are distinct, record whether the local *smaller* roots at the two primes belong to the same endpoint. In formulas, this is the XOR of the two comparisons x mod 7 > y mod 7 and x mod p > y mod p. It is unaffected by simultaneously swapping x and y. It selects one CRT pairing, restoring the folded point and the circle side exactly. The straddles on every p≥53 from the preceding note make one bit necessary, so the budget is sharp in that range.

## No fixed quotient modulus does the job

For **any fixed positive integer L**, infinitely many such sevenfold pages have two opposite-side points with the same S, r, and quotient modulo L. Take h=7L and an odd prime p large enough that R≥16(h+2), with M=7p=4R±1. Choose S nearest to sqrt(2R²−p²) with parity p+h. Use v=p−h and p+h in the coordinates ((S+v)/2,(S−v)/2). The parity gives integer points. Since p≥R/2 and h≤R/16, the smaller change 2ph−h² is at least 15Rh/16>3R+1, which exceeds the rounding error in S². Both points are strictly within the box: S>R, p>h and S+p+h < (4/3)R+4R/7+h+1+1/7 <2R (using h≤R/16 and R≥16(h+2)). Therefore both are in the cap chart and straddle the circle. Their products differ by ph=LM, so their oriented residues and their quotient residue mod L agree.

At the archived Chan–Pak numeral M=5789 with R=1447 and L=2: the layer S=1871 contains (1342,529) and (1356,515). They share residue 3660 and even quotients 122 and 120, yet squared norms 2,080,805 and 2,103,961 lie on opposite sides of R²=2,093,809. The CRT matching bits are 1 and 0.

This is a concrete instance where a structured bit beats any fixed stack of low quotient digits (combine finitely many quotient moduli by lcm). It is analogous to keeping the paired filtration weights rather than marginal totals in the [Project Zeros sharp transport comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md). It does not give a marked first crossing along an actual Collatz orbit.
