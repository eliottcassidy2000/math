# The six flags in “Beal’s conjecture and primes of order three”

Source: [OpenAI's December 14 preprint](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf), especially §3. This note checks the flag arrangement and covers; it is not a verification of the independent spectral height inequality or of the complete Beal claim.

## Two primes forced by six primitive lines

Write the short lines in the paper's order as (0,1), (1,−1), (1,0), and the long lines as (2,−1), (1,1), (1,−2). The primitive absolute determinants of two distinct shorts are all 1; of two distinct longs, all 3. The cross determinant matrix in these orders is
```
2  1  1
1  2  1
1  1  2
```
Thus the whole reduction diagram is exact:
- modulo **2**, three separate short–long collisions, one perfect matching;
- modulo **3**, the three long flags coalesce, and the shorts remain three separate directions;
- modulo **5** the six flags are all the points of P¹(F₅);
- at every larger prime all six stay distinct. Each collision at 2 or 3 disappears on reduction modulo the square of that prime for primitive lines.

This proves, directly on the rational line arrangement, why **2 and 3** can appear as exceptional coincidence primes and why **5** is the first possible good prime. It does not replace the paper's finer local derivative estimates at those primes. The determinant picture is a literal matching at 2, not just a numerical similarity to a tournament matching.

There is an Eisenstein-lattice explanation. In coordinates represented by x−yζ the norm is x²+xy+y². The three unoriented unit lines give the shorts; multiplying them by the norm-three element 1−ζ gives the three longs. Thus their two archimedean lengths differ by √3, and the ratio of normalizing squared lengths is 3. Modulo 2 that multiplier is a unit in F₄, permuting its three nonzero residues; modulo 3 its image lies in the unique ramified line. The absolute determinants above record both facts with the flags kept in the same basis.

## Degrees 6 and 12 encode different branching, not merely a doubling

Use the paper's D and X and let z be the base coordinate. Over the complex numbers, the branch profiles over z=0,∞,1 are respectively
```
D:  (2,2,2), (2,2,2), (3,3)
X:  (4,4,4), (4,4,4), (3,3,1,1,1,1,1,1).
```
These follow before any height calculation: cube followed by a fractional linear map followed by power 2 or 4. The three flags over each of D's two distinguished values have contact multiplier 1/2. On X at z=1, exactly six of twelve are simple flagged preimages, so they retain the whole contact, but occupy only half the fibre. The height denominators 6 and 12 are degree reciprocals. The Riemann–Hurwitz ramification deficits total 10 and 22, respectively, as they must for maps of those degrees from P¹.

One can sharpen the difference by computing the normal closures over C. D is Galois of order six (the cube rotations and inversion from the paper). For X write z=t⁴ and f(t)=(1+t)/(1−t). Over C(t) the quadratic-looking substitution in the paper is actually a cyclic *cubic* adjunction, u³=i f(t). Rotating t→it gives the other independent cube class i f(it). Each has two simple zero/pole places disjoint from the other's; opposite rotations yield inverse cube classes. Thus the normal closure over C(t) has degree 9. The rotation lifts via (u,v)→(v,−1/u) and has order four. The group over C(z) is (C₃×C₃)⋊C₄ of order **36**, and its normal curve has genus **4**: inertia orders at 0,∞,1 are 4,4,3, so 2g−2=36(−2+3/4+3/4+2/3)=6.

Even over the common intermediate parameter r=t², D's cube class does not come from X's normal closure. In C(t) it is f(t²); the orders at t=1,−1 are *equal* (both −1), whereas any combination of f(t) and f(it) has opposite orders at those two places modulo 3. Hence it adds a third independent cube class. The combined normal closure has order **108** and genus **10** by the same inertia calculation. These last numbers are consequences of the equations, rather than numbers used as inputs to the paper's estimates.

This is a useful exact comparison with the [marked-gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4faead6b7fac62badc11c74121b4bee281406267/marked-tournament-projection/alexander-horned-sphere-marked-gluing-obstruction.md): the same marked flags and a common intermediate parameter do not identify the higher comparison. The ramified height ledger is analogous to the [integral-basis comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4809d1839782505347d3a8c9dbda62b4ef24bb77/sources/project07-integral-basis-rounding-and-order-defect.md), but no equality between those local operators and the spectral inequality is implied.
