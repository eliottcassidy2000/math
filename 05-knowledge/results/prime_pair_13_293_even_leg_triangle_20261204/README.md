# The 13–293 pair and the 15–21–35 difference triangle

## Three pairs, three predicates, and a shared affine map

The contextual reading of {13,293} is the prime pair 293=21·13+20 in [OEIS A136079](https://oeis.org/A136079). Compare the old [untouchable/Chan–Pak split](../aliquot_untouchable_pair_sevenfold_dyadic_barrier_20261204/README.md) and [equivalence test](../prime_untouchable_chanpak_equivalence_test_20261204/README.md). The three pairs do not have the same status. For the aliquot sum s, neither 2 nor 5 has a preimage. The values 7,21 have preimages but are impossible tournament path counts. By contrast both 13 and 293 are aliquot values and both are ordinary tournament path counts. Direct outgoing-mask witnesses labelled from zero are
    H=13:  (6,16,10,19,5)
    H=293: (236,229,88,194,107,76,128,52).
A forward subset DP verifies both. The standard inverse aliquot bound is 4n≤(s(n)−1)² when n is composite and not a prime square: the least prime p and n/p are distinct proper divisors, so p+n/p≤s(n)−1. Prime squares have s(p²)=p+1. With this bound, a divisor sieve gives complete fibres:
    2,5: empty
    7:   8
    21:  18,51,91
    13:  27,35
    293: 715,3091,6187,7627,10291,12667,13747,19291,20227.
None of the listed odd targets has a prime-square exception. For 2 and 5 use the same bound and check the two possible exceptional prime-square bases 1,4 are not prime.

Set L(x)=21(x+1)−1. Then L(13)=293, while L(5)=125=5³. In fact L(x)=x³ at just one positive integer, 5, because (x³+1)/(x+1)=x²−x+1 and x²−x+1=21. This puts the old A002061 value at 5 into the prime-to-cube transition. Another exact route is 13=s(35), 293=s(55·13). For prime p coprime to 55, s(55p)=17p+72; it agrees with L(p) if and only if p=13. Thus the new bridge singles out 13 through the old triangular–Fibonacci number 55. This is not an equivalence of the two gap conjectures.

## Same Euclid rail, exact Pell splice

Both 13 and 293 are primitive hypotenuses with fixed smaller Euclid parameter 2:
    m=3:  (5,12,13)
    m=17: (285,68,293).
In general c(m)=m²+4, and c(M)=L(c(m)) is equivalent to M²−21m²=100. The norm-one unit 55+12√21 sends (M,m) to (55M+252m,12M+55m), preserving oddness and generating infinitely many positive pairs of primitive triangles from (17,3). This does not assert prime pairs along the orbit. Indeed along this orbit m² and M² have the same residue mod 5, alternately 4 and 1, so on every odd-numbered iterate both hypotenuses are divisible by 5. For completeness all positive odd parameter solutions reduce to exactly six seeds under this unit: (11,1),(17,3),(25,5),(115,25),(179,39),(353,77). To see it, reduce α=M+m√21 into 10≤α<10(55+12√21); with norm 100 this implies 0≤m<120 and the unit preserves parity. Enumerate odd m<120 for a square 21m²+100.

## Why 8,12,20 occur beside 4,12,24,40,60

Read the latter list as b(n)=2n(n+1)=4T_n (the consecutive-hypotenuse branch), beginning at n=1. Given coprime odd factors u=2i+1<v=2j+1, the primitive triple has odd leg uv and even leg (v²−u²)/2=b(j)−b(i); its hypotenuse is (u²+v²)/2. In the square-height picture the even legs are differences, and the hypotenuses are the corresponding arithmetic means. Thus for factor labels 3,5,7 the odd legs are the multiplicative triangle {15,21,35}, and the even legs are the additive triangle
    8=(25−9)/2=12−4,
    12=(49−25)/2=24−12,
    20=(49−9)/2=24−4=8+12.
The hypotenuses are 17,37,29 (using the order 8,12,20). The two complete triangles with even legs 12 and 20 have area 210. The product of the three odd legs is 105², and their sum is 71; taking their pairwise gcds recovers 3,5,7, so nothing about the factor labels is lost. The 3,5,7 row is also the reversible coefficient row (1,15,71,105) of (1+3t)(1+5t)(1+7t). Link to earlier [same-odd-leg ratios](../consecutive_pythagorean_leg_square_splice_20261204/README.md) and [area-210 elliptic identity](../triple_15_112_113_20261201/ARITHMETIC.md).

**An exact uniqueness explanation for the area repeat.** Area for (u,w) is uw(w²−u²)/4, so equality with the (v,w) area is equivalent to w²=u²+uv+v². Impose the arithmetic progression u,v=u+d,w=u+2d. This reduces to (u+d)(2u−3d)=0; positive solutions are precisely scalings of 3,5,7. Pairwise coprimality removes every scaling but one. The (15,8,17) triangle from the third edge has area 60; it is not itself an area-210 member. The (15,112,113) triangle has area 840 and its half-scale triangle is the separate third point of the old area-210 chord.

**A second exact finite split.** For three consecutive odd factor labels u,u+2,u+4, both short factor intervals always have integral transfers to their respective consecutive triangles, by the s=1 rule of the [integer transfer note](../consecutive_pythagorean_leg_square_splice_20261204/README.md). The long interval is integral iff u+2 divides 15. Excluding u=1 (a trivial transfer), the only packets with all three integral are (3,5,7) and (13,15,17). The first produces ratios 14,51,11 in left/right/outer order; the second 679,1016,407. The 13 and 17 of the second packet are also the lower hypotenuse and the larger upper Euclid coordinate in the 13→293 Pell splice, but these are distinct readings.
