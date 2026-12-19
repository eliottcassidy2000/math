# Exact raw-height transport from the square to the hexagonal Pollock chart

Let (F(z)=(z^3-z)/6) and (O(z)=(2z^3+z)/3). For positive integers (a,k), compare these quartets of shifted indices:
```
S  : 3a+7k, 3a-7k, a+7k, a-7k
H− : 3a+8k, 3a-8k, a+2k, a-2k
H+ : 3a+3k, 3a-3k, a+13k, a-13k
```
The first re-pairs into two equal-center pairs at (2a), with offsets (a+7k,a-7k). The other two have centers (a,3a), so they lie in the hexagonal section defined in [Euler's square/hexagon note](https://github.com/eliottcassidy2000/math/blob/decfa3d8c85f5e9a6888f4f47e4d1dffcc8b60fc/research/euler-pollock-square-and-hexagonal-four-term-sections.md).

**All three quartets have the same raw (not normalized) sum of any odd cubic plus linear function.** They have the same sum (8a). Their cube sum is (56a^3+1176ak^2), by ((z-v)^3+(z+v)^3=2z^3+6zv^2) and
```
7²+3·7² = 2²+3·8² = 13²+3·3² = 196.
```
Equivalently the triangular-lattice points ((7,0),(5,3),(8,-5)) all have norm (x^2+xy+y^2=49); the pair displacement at the large center is (x+y), and the small-center displacement is (x-y), up to sign. This is a triangular-lattice analogue of the square-lattice Pythagorean switch, but the chart change preserves the raw target, not just the label.

## A positivity transfer

In the window
```
max(2k+2, ceil((8k+2)/3)) ≤ a ≤ 7k+1,
```
the square quartet S has at least one index below 2. H− has all four indices at least 2. Except at a=3k or 5k, they are distinct: only cross-center equality is possible and solving for it gives those two values in the window. Adding any distinct fifth index at least 2 gives a positive five-term tetrahedral target; adding three positive singleton terms gives the octahedral analogue. For example, a=4,k=1 gives S=(19,5,11,-3) and H−=(20,4,6,2); with fifth index 3 the exact tetrahedral total is 1380. This is an explicit repair of the fixed-chart certificate, not a density claim or a solution to Pollock.

## The lost bit is a quadratic moment, not an odd one

Relative to S, the changes in the sum of squares are (-60k^2) and (+160k^2) for H− and H+, so the two hexagonal modes differ by (220k^2). In particular these are not just permutations of the slots. The 60 echoes the old level-five arithmetic symmetry index and 220 the aliquot work; neither supplies the mechanism. The mechanism is the matching pair of first and third moments, with the second moment deliberately free. The first/third-moment register is like the Gilbreath two-tape inverse fiber: an additional named read can tell certificates apart even when the target read cannot. The different pair centers are the marked seam, analogous to the older Petersen port-energy distinction, not a claim of equivalence between the graph problems.
