# The optimal height-14 reflected shelf still fails the prime wheel

Apply the prime admissibility test to [Heraclitus's exact cap-14 nested reflected construction](https://github.com/eliottcassidy2000/math/blob/7fbfc709a50e760df804135996682b636b6af63e/research/heraclitus_gilbreath_exact_reflected_flag_minimum_height_fourteen_20261216.md), with exact terminal row (0,0,1,0,0). For a reverse-depth t raw row g_i, allow an arbitrary uniform **half-gap padding** B and positive dilation lambda, so the proposed prime gaps are 2(B+lambda*g_i). Their first absolute-difference row forgets B and dilates every entry by lambda. We test whether the resulting prime tuple is admissible (no prime covers every possible choice of starting residue). Admissibility is necessary, not sufficient for prime realization.

For every t>=19, the exact least admissible dilation, in absolute phase t mod 8, is
```
phase       0   1   2   3   4   5   6   7
lambda_min  3  21   3  15   3   3  15  15.
```
In particular **no uniform padding gives the unit flag** along this cap-14 family. The earlier [cap-16 prime-wheel veto](https://github.com/eliottcassidy2000/math/blob/2af2e6f0e0feb736b7900cca387b97b4794e471a/research/weil-gilbreath-reflected-lift-dyadic-prime-wheel-obstruction.md) uses a different row; in the sharp lower-cap family the mod-5 obstruction appears in three phases.

## The long plateau and the short list of wheel residues

For t>=19 the padding entries C_5 through C_(t−3) of the cap-14 row are zero, a block of t−7 equal half-gaps. Thus the proposed tuple includes t−6 consecutive equally spaced vertices of step 2B. Every odd prime p<=t−6 must divide B, since otherwise just that block covers all residues mod p. Put P_t=product_(3<=p<=t−6, p prime) p.

When p|B, the support of the prospective prime tuple modulo p, up to translation, is 2 lambda times the set S of partial sums of the unpadded row. The plateau contributes just one distinct element. The eight exact sets are:
```
0  0,2,7,13,27,41,55,65,73,75,77
1  0,1,2,5,13,27,41,55,65,67,71,73
2  0,1,3,6,12,26,40,50,58,62,68
3  0,1,4,10,24,38,52,62,64,70
4  0,4,8,13,21,35,49,63,73,81,83,85
5  0,1,6,7,13,27,41,55,65,67,71,73
6  0,1,3,10,18,32,46,56,64,68,74
7  0,2,5,6,14,28,42,56,66,68,74
```
These are obtained by adding P(t), C_0,...,C_4, the zero plateau, and the final four traveling entries. The table is readily replayed on t=32,...,39; beyond t=19 only zero copies are added within each phase. Each set has at most 12 members, so the only full odd wheels possible are 3,5,7,11. The complete-wheel lists are {3}, {3,7}, {3}, {3,5}, {3}, {3}, {3,5}, {3,5}, respectively. All those primes are forced into B, so must divide lambda as well to collapse their full wheels. Conversely choose B a positive multiple of all odd primes through t+6, the number of tuple vertices, and choose lambda as the indicated minimum. Each prime through that cutoff now misses a residue, as does any larger prime by cardinality; mod 2 is handled by an odd initial vertex. This proves necessity and sufficiency, including exact minimal dilation. The unit-dilation obstruction also holds for actual prime tuples even if they start at 3: the long plateau forces 3|B by covering each residue at least twice otherwise, and, if the first prime is 3, every displayed set has a further positive partial sum divisible by 3. An initial 2 cannot start a prime tuple with positive even gaps.

## Primorial cost with only a bounded multiplier

At the minimal lambda and sufficiently large depth the least positive admissible B lies in
```
P_t <= B_min <= 73 P_t .
```
Moreover some B in this range is divisible by no prime in (t−6,t+6]. To see this, choose B=P_t u with 1<=u<=73. At each odd prime p in that short interval, t sufficiently large makes every such B a unit. Normalize the plateau to residues 0,1,...,t−7 by dividing by 2B and translating. Demand that the next residue t−6 remain missing. An outside vertex i has normalized form i−i0 + lambda (G_i−G_i0)/B, where i0 is the first plateau vertex and G denotes the unpadded partial sums. The terms G_i−G_i0 outside the plateau are nonzero and have magnitude <=85: the adjacent gaps on each edge of the plateau are positive. For p>21·85, each outside vertex can forbid at most one u residue, since solving for B is a linear equation after multiplication by B. There are exactly 12 outside vertices and at most six odd primes in the interval. For p>73 each forbidden residue excludes at most one of the 73 candidate u, so at most 72 are forbidden in all. This proves the upper bound and the optional nondivisibility statement.

The shift must therefore pay an exponential-in-depth primorial even before any primality test. If the plateau were made of **consecutive** primes, its first prime would also exceed 2B, by Bertrand's postulate. The conclusion concerns this specific optimal cap-14 chart and affine repairs of its top row, not all bounded reflected lifts, actual prime shelves in general, or a proof of Gilbreath.

Archive transfers: [ramified integral normalization](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) motivates pricing lost prime layers separately; [the two independent transitions at 65](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) suggests distinguishing the bounded shape from whether it is admissible in the target model; [Golay centroid fibers](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggest keeping the plateau residue and outside vertices rather than pooling their cardinalities.
