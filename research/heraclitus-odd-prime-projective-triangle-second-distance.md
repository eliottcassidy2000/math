# The second odd-prime triangle distance after merging projective reads

Take the normalized phase register on V=F_p^r, N=|V|, p odd, and merge proportional nonzero rows. Combining the [projective multiplicity calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/4b483010981b79a1367ab7935a6a0e182acb2fc1/abstract-concepts/witt-odd-prime-triangle-projective-bank-distance.md) with the [ordered two-point overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5518bb3ef46701e328bd5447c0cda0b10e9778c8/sources/split-witt-odd-prime-triangle-second-shell.md) gives the first two nonzero merged weights:

| Alphabet and range | First weight | Second weight |
| --- | ---: | ---: |
| p>=5, N>=37 | (3N−3)/2 | 3N−8 |
| p=3, N>=81 | (3N−7)/2 | 3N−12 |

The second shell consists exactly of two equal nonzero changes at distinct nonzero a,b, neither twice the other, modulo a linear phase. The number is
`(p−1)(binom(N−1,2)−(N−1)/(1+[p=3]))`.
This is the projectively merged bank, not the ordered bank or the bank with diagonals discarded.

## The merged cutoff still forces a sparse phase

Write W for ordered weight and d for merged weight. For p>=5, 2d=W+J where J is the number of failed diagonals. Thus d<=3N−8 implies W<=6N−16. For p=3, W=2d+2K where K counts failing antipodal projective classes, so d<=3N−12 gives W<=7N−25 since K<=(N−1)/2.

In the respective ranges W/N²<1/6. The [majority-difference calculation](https://github.com/eliottcassidy2000/math/blob/693d2d11a918e4fbb96ce02c0b5467437e2193dc/research/heraclitus-odd-prime-oriented-triangle-register-minimum-distance.md) subtracts a linear phase with at most W/(N−2W/N) remaining points. The two bounds above make that number strictly less than 8 and 9 respectively (substitute, then multiply by the positive denominator). For 3<=h<=7 or 3<=h<=8, the bound 3hN−6h² for ordered reports meeting one marked role strictly exceeds the applicable cutoff; by concavity it suffices to check the two endpoints. Hence h<=2.

## What merging does to the two-point overlaps

Let A,B be the changes at distinct nonzero a,b. The two individual ordered supports each have 3N−5 positions. Without a doubling relation, their overlap has two slots with coefficients (+1,+1) and four slots with opposite signs. Consequently their combined ordered weight is minimized at A=B, giving W=6N−20. For p>=5 all four involved diagonals (inputs a,b,a/2,b/2) are distinct and survive, so J=4. For p=3 both antipodal projective classes survive, so K=2. These yield the second weight in the table. If A≠B, the ordered weight is strictly larger, with the same J or K.

For p>=5 with b=2a, the supports share two positive-positive slots, two opposite-sign slots, and the diagonal at a. The three associated cancellation conditions are B=−A, B=A, and B=2A; they are mutually exclusive. If the diagonal cancels, W=6N−16 and J=2. If it survives, W>=6N−17 and J=3. So the merged weight is at least 3N−7. For p=3 the doubling case is b=−a: the four shared ordered positions all depend on A+B. If this vanishes, W=6N−18 and K=0; otherwise W=6N−14 and K=1. Both give merged weight strictly above 3N−12.

This exhausts all cases at or below the claimed second distance. Sparse phases represent unique cosets because the difference of two such representatives changes at most four points, less than the support N(1−1/p) of any nonzero linear phase in these ranges. There are N−1 doubling pairs except in characteristic three, where each antipodal pair is generated twice. Multiplying the remaining unordered pairs by p−1 gives the shell count.

## Direct two-point check

Use digitwise addition in base p. Fix a=1 by linear symmetry and normalize A=1; loop over b≠0,1 and B=1,...,p−1. For each assignment evaluate the ordered bank and count failed diagonals, or failing antipodal projective classes in characteristic three. The exact minima over this two-point sector are 103 at (p,N)=(37,37) and 231 at (p,N)=(3,81). In both, the minimizing B is 1 and the excluded doubling partners are precisely as in the formula. At (3,27) the same two-point computation gives 69 but the full second shell at that size is not claimed here. Merging reads changes the numerical distance; no cross-prime coherence is supplied.

## Hiding two independent phase changes is a different question

The second generalized Hamming weight is **3N−6** for p>=5, and **3N−10** for p=3, in the same ranges. This is the size of the smallest set of erased merged rows that kills a two-dimensional phase subspace. Compare the [ordered two-dimensional erasure weight](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b406f4d219b052319d026b6874105622f87a5fd9/sources/split-witt-odd-prime-triangle-second-erasure-weight.md).

If a candidate plane has support at most the claimed value, each of its vectors has W<=6N−12 (p>=5) or W<=7N−21 (p=3). Both still satisfy W/N²<1/6 in the stated ranges. The majority bound leaves at most eight nonzero phase points; the endpoint checks at 3 and 8 in 3hN−6h² exclude every size above two. These sparse representatives add and scale in a common gauge: any failure of additivity would be a nonzero linear phase supported on at most six points, impossible. If two basis representatives had support union of size above two, some linear combination would have at least three nonzeros (with union size three they can overlap in at most one position, so at most one nonzero scalar is forbidden; a disjoint union has no cancellations). Thus a candidate plane must be the two-point coordinate plane.

To hide that plane, erase the union of both individual row supports, without counting any amplitude-specific cancellation. With neither point twice the other, the ordered union has size 6N−16. For p>=5, four diagonal slots contribute to the correction J, yielding 3N−6; if there is a doubling relation, the ordered union is one larger but J is one smaller, so **every pair** is optimal. For p=3, the two distinct antipodal classes subtract two from half the ordered union, yielding 3N−10; an antipodal pair instead gives 3N−8, so precisely the non-antipodal pairs are optimal. In particular the first individual second-shell classification excludes all doubling pairs, while the generalized erasure optimum in characteristics >=5 does not.
