# Three cube clocks on a primitive right triangle

The [decimal digit-cube note](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md) distinguishes the digit function from ordinary cubing. Here the ordinary powers act on a primitive triangle (a,b,c), with a odd, b even, c the hypotenuse. There are two different ordinary actions: independent powers of the three coordinates and cubing on the circle group.

## 1. Coordinate powers: exact closure test

The difference of squares after cubing is
`a^6+b^6-c^6 = -3a²b²c²`,
by substituting c²=a²+b². Thus one step closes modulo M iff M divides 3(abc)². If it closes once, it closes forever: subsequent products are successive cubes of abc. Every primitive triangle has 4 | b, 3 | ab (squares mod 3), and 5 | abc (nonzero square residues ±1 mod 5); exactly one coordinate is divisible by 5. The triangle (3,4,5) attains abc=60. Consequently the universal moduli are exactly the divisors of 10800 = 16·27·25. For comparison, coordinate squaring gives defect −2a²b²; the universal moduli for that step are exactly the divisors of 288, since 12 | ab and (3,4,5) has ab=12.

- Modulo 4 the primitive triple is fixed, not merely right: the even leg is already zero and odd cubes keep their residues.
- Modulo 10 cubing is inversion on the units, and a period-dividing-two permutation on all ten residues (swap 2/8 and 3/7). The triangle stays right. The factor of 5 in the closing test can live on any one of its three sides.
- Modulo 11 the hypotenuse cannot vanish: −1 is a nonsquare, so that would force both legs zero, contradicting primitivity. Closure at every phase occurs exactly when a leg vanishes modulo 11. Otherwise closure occurs only at times divisible by four.

For the last statement, normalize by c and square the two legs. The nonzero squares modulo 11 form μ5={1,3,4,5,9}, and the only unordered nonzero square pair summing to 1 is {3,9}. Independent cubing sends 4→9→3→5→4. The pair visits {3,9}, {3,5}, {4,5}, {4,9}, then returns. The squared-leg sum minus 1 is therefore exactly 0,7,8,1,0 modulo 11. Squaring runs the pair cycle backwards. This holds irrespective of sign and order of the two legs. In particular the individual phases can all be periodic without the joint right-angle constraint being preserved at intermediate times.

On the consecutive-hypotenuse branch (t,(t²−1)/2,(t²+1)/2), t odd, closure mod 11 for every phase is exactly t=0,±1 mod 11: the odd leg accounts for 0 and the even one for ±1. Mod 5 the divisible slot is odd leg, even leg, hypotenuse according to t=0,±1,±2 respectively. These tests are independent by CRT. The familiar t=3,5,15 all have the same normalized defect word modulo 11, despite having different side sizes. No finite congruence color identifies a single t from the infinite branch.

## 2. True cubing: preserve the right triangle by mixing the legs

Use z=(b+ia)/c. Instead of cubing the three coordinates independently, cube z. Its signed integral output is (A,B,C)=(a(3b²−a²), b(b²−3a²), c³). This preserves A²+B²=C² over the integers. It preserves primitivity: a common prime would divide c, hence is odd and divides neither a nor b, and reducing A modulo that prime gives 4ab², nonzero. For (3,4,5) the output is (117,−44,125).

Modulo 11, c is invertible and z lies in the cyclic norm-one group of order 12 in F_121. Its cube lands in the subgroup of order four, exactly the axis directions. Independent cubing rotates the fifth-root labels; true cubing erases the order-three component of a different group. On points of x²+y²=1 over an odd prime field, the group order is p−(−1/p): use the norm-one torus for nonsplit primes and (x+iy) for split primes. After k true cubes its image has size (p−(−1/p))/gcd(p−(−1/p),3^k). All points land on axes in one step exactly for p=3,5,11,13, the primes for which this group order divides 12. The 11/13 pair gives the same collapse from opposite sides of the split/inert distinction. This is a statement about the affine circle, so when applying it to triangles at split primes it requires p∤c.

The literal c−b=1 branch is not invariant under true cubing either. Factor the two signed gaps:
`C−B=(c−b)(c+2b)²,quad C+B=(c+b)(c−2b)².`
On the t-branch these are ((3t²−1)/2)² and t²((3−t²)/2)². For every odd t≥3 both exceed 1. True cubing retains the geometry but leaves the original thin family.

## 3. What transfers

This gives a small model of why preserving individual clocks or matching residues need not preserve a construction. There are three separate tests: the coordinate report, the joint closing defect, and a mixed update that preserves the relation identically. The fifth-root clock and the order-three collapse are not decimal digit dynamics, a Collatz descent, or an existence test for Moore graphs. The bridge to the earlier digit result is specifically that only moduli dividing 3 see digit-cubing as a function of the input residue; coordinate Pythagorean cubing has the different, much larger universal modulus 10800.
