# An exact unit move at 5988, variable centers, and score transport

Use Theta(x)=(x^3-x)/6 (ordinary tetrahedral index x-1).

## Three nondegenerate diagrams, no effective fixed-center rotation

The full positive five-row counts are 32 at 5988 and 30 at
5989. Among the first set the three equal integer-center marks
with at least one nonzero offset are as follows; there is also
one degenerate all-zero offset pair of pairs at center 2.

| Sorted indices at 5988 | Singleton index | Equal center | offsets | Norm |
|---|---:|---:|---|---:|
| 3,5,13,21,29 | 3 | 17 | 12,4 | 160 |
| 8,16,18,20,26 | 20 | 17 | 9,1 | 82 |
| 12,12,17,24,24 | 17 | 18 | 6,6 | 72 |

Each norm has exactly the displayed unsigned unordered
representation by two squares. Therefore an integral rotation
at the fixed center cannot change any of the diagrams. Moreover,
even allowing zero padding at 5989, no representation keeping
the respective singleton has the original total index sum.
In particular keeping the sum of the two centers cannot work
here, even if one allows half-integer centers.

But changing the centers works. Keep index 20 (row length 1330)
and make this four-row replacement:

    (17 +/- 9), (17 +/- 1)  -->  (17 +/- 4), (19 +/- 5).
    (84,680,969,2925)       -->  (364,455,1540,2300).

The marked score rises by one. Explicitly 2(Theta(19)-Theta(17))
+17*16+19*25-17*82=1. All four other rows
change. At 5989 this singleton also has another all-four replacement
and more than one less-constrained replacement; the claim above
is of the specific displayed solution.

## Exact recentering criterion

Since Theta(c+u)+Theta(c-u)=2Theta(c)+c*u^2, keep the
first center c and move the second from c to c+h.
The unit edit from old offsets (u,v) to new offsets (U,V)
requires, and together with the displayed integer equation is
equivalent to,

    c divides h*V^2+(h^3-h)/3-1,
    u^2+v^2-U^2 =
      V^2+h*c+h^2+(h*V^2+(h^3-h)/3-1)/c.

All indices must be admissible independently. This isolates a
congruence gate and an actual size/representation gate.

**Infinite family through the 5988 witness.** Set h=2,v=1,
choose V=5 mod 10 with 3 not dividing V, and set

    c=(2V^2+1)/3, M=(7V^2+20)/15,
    u=(M+5)/2, U=(M-5)/2.

Then u^2-U^2=5M, the displayed unit criterion holds, and every
index is at least 2 for V>=5. The V=5 member is the witness.

**One unit seam at every integer center c>=6.** Set h=1,V=1,
let v=1 for even c and 0 for odd c, and take
u=(c+3-v)/2,U=u-1. Then
u^2+v^2-U^2=c+2, because v^2=v. All indices are positive;
any fixed singleton can be appended to both diagrams. This
answers an adaptive-center question affirmatively but does not
give a successor at each prescribed height. The constructed
four-row height is of order c^3. Even letting the fifth term
vary independently gives only O(X^(2/3)) candidate starts
through X for this particular family. The real Pollock gate is
to prescribe the starting height as well.

## A concrete tournament that moves the same information

Mark five vertices with outdegree-plus-one scores
(8,16,18,26,20). Move to (13,14,21,24,20) via twelve
genuine arc flips in a 45-vertex tournament. Four disjoint
transit vertices each route one unit of outdegree from a
losing mark to a gaining mark, using two arcs and leaving
their own scores unchanged. Four more vertices spend one
outdegree each on the remaining mark increments. Choose
their initial outdegrees (8,8,7,6); the last 32 vertices
supply fixed arcs to set the initial scores. See check.js
for a deterministic construction and complete enumeration.

The sum of binomial(d_i,2) on the marks rises by
(62-3*4)/2=25 (the changes in the first and second moments
of outdegree-plus-one are 4 and 62). The four donors reduce
the same sum by 25. Thus the total number of directed
triangles stays exactly 1569 in both tournaments, while the
marked cubic score rises from 5988 to 5989. The marked
singleton's arcs do not change. Score transports are
elementary root-lattice moves e_i-e_j in the sum-zero
lattice. That group structure does not imply that all
such formal transports are available in a given orientation.
Nor is the marked cubic score a Hamiltonian-path count.

## Collatz, and what the shared exponents do not prove

For the shortcut odd map O(x)=(3x+1)/2, the affine
composition law is (A,B)(C,D)=(AC,AD+B), with guard that
the actual inputs along the word are odd. The two-odd
slope and intercept are 9/4 and 5/4. The three-odd ones
are 27/8 and 19/8. The latter slope is exactly lambda-1
for the rational quadratic 3-cycle return lambda=35/8,
as in the [previous multiplier note](../multiplier35_8_mixed_radix_periods_20261203/README.md).

27 starts 27 -> 41 -> 62: exactly two odd shortcuts,
then halving to 31, which has a five-odd burst. 127=2^7-1
has seven at once: O^j(2^m-1)=3^j*2^(m-j)-1 for
0<=j<=m, so it reaches 431 after three and 2186 after
seven. The first k odd inputs correspond to x=-1 mod 2^k;
one cannot read the word just from the real slope. The
new 9/4 matrix-multiplication result is an upper bound
(see [the paper](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex)),
not a proof of optimality or a consequence of the Collatz
affine law. The transferable idea is composable local moves
with a separate guard and a separate invariant/readout.
