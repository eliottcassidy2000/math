# The square-shell rotation graph is a folded cube

Start with [Euler's exact Gaussian denominator labels](https://github.com/eliottcassidy2000/math/blob/987102274790b245606ffe32fa4eae4e84ea0cdb/research/euler-pollock-pythagorean-turn-denominator-primitive-pairs.md), the [equal-center Pythagorean and hexagonal sections](https://github.com/eliottcassidy2000/math/blob/decfa3d8c85f5e9a6888f4f47e4d1dffcc8b60fc/research/euler-pollock-square-and-hexagonal-four-term-sections.md), and the [archived Petersen packet](https://github.com/eliottcassidy2000/math/commit/3c963603ea88d55fe1d050d4d6d9bf2b37430b5d). These graphs track a literal move on a fixed norm; not all radii give initial representations.

Let N admit a primitive Gaussian point. Mark one of the two conjugate factors for every odd prime divisor of N, say k primes. Signs, conjugacy and interchange of the planar offsets generate the dihedral symmetries of the square. The units remove the overall Gaussian unit, and conjugation complements all k bits at once. Thus the unordered absolute offset pairs are the vertices of the cube with antipodes identified. Connect when representatives are related by a turn with denominator a power of a *single* prime. By Euler's formula this is precisely changing one factor, hence the graph is the antipodal quotient of the k-cube. The argument applies to prime powers in N: the allowed single change uses the full exponent. A chain using only a subset of primes cannot change the other marked bits, except for simultaneous complement after forgetting the representative.

## First shell where positivity disconnects this graph

For k≤3 the quotient simple graph is complete: two nonidentical codes modulo simultaneous complement differ after a choice of representative in just one coordinate. For k=4 it is K₄,₄, since codes of opposite parity differ in one or three places and same-parity codes cannot be adjacent. In the equal-center four-tetrahedral packet m±x,m±y, the positive-tetrahedral requirement is x,y≤m−2. This induces the graph on the surviving offsets; a complete graph cannot disconnect under this operation.

The least possible N with four odd split primes is 5·13·17·29=32045. Its entire sorted primitive offset list, in order of increasing larger coordinate, is
```
(122,131), (109,142), (86,157), (74,163),
(67,166), (46,173), (19,178), (2,179).
```
At m=144 the first two are the only eligible primitive packets, and their possible direct turn denominators after the square symmetries are 221=13·17 and 145=5·29. Neither is a prime power. The two packets are (13,22,266,275) and (2,35,253,286); both have the same four-term value and four distinct positive tetrahedral indices. At m=159 the third packet enters the same bipartition side. At m=165 the fourth enters the opposite side, making the first four a connected star; all greater centers stay connected. Thus 32045 is the smallest squared norm with a disconnected positive primitive shell for this move set. The list is exhaustive either by iterating x≤√(N/2) or by the eight factor-choice classes. This does not assert disconnection if multi-prime denominators, three-axis turns, a moving center, or intermediate nonprimitive states are allowed.

## Petersen as a literal induced slice

For k=5 the quotient is the Clebsch graph. Delete the class of a reference bit vector and its five single-factor neighbors. The ten remaining classes have unique representatives differing from the reference on two marks. Two such codes are adjacent precisely when their two-element sets are disjoint: the difference has size four, equivalent to changing one mark after complementing. This is Kneser KG(5,2), the Petersen graph. The smallest odd shell for this construction is 5·13·17·29·37=1185665. This deletion is by marked prime distance, not a claim that the positivity cut removes exactly that neighborhood; that distinction is necessary to transfer the Petersen picture back to Pollock.

Replay of the eight-point shell used the direct denominator formula N/gcd(N,xx′+yy′,xy′−yx′), both with and without interchanging the second endpoint. The sixteen edges are exactly the Cartesian set between the index classes {0,1,2,4} and {3,5,6,7} in the sorted list.
