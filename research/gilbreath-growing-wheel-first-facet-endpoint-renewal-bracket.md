# The growing-wheel first defect facet ends between 0.168880 and 0.168920

For the alternating half-gap target, normalize selected sites r and defects d by the number of eligible sites. In the limiting convex tradeoff for growing wheels, the first facet r=1/2+2d has far endpoint d_* satisfying
```
0.168880 < d_* < 0.168920.
```
This is strictly beyond the [two-wait insertion guarantee 7/48](https://github.com/eliottcassidy2000/math/blob/768f329e1d606529f53108f8eb213be7055665b1/research/gilbreath-growing-wheel-first-defect-edge-two-wait-insertions.md). The bracket is certified by integer counts, not sampling. It concerns the limiting convex tradeoff, not convergence of the exact finite-wheel facet endpoints, and not attainment among actual primes.

## A five-letter renewal in the weighted matcher

Use the [fair-color support-function transfer](https://github.com/eliottcassidy2000/math/blob/5dcd1001049e2542c0a444fb57c4069862d4ff88/research/gauss-gilbreath-weighted-growing-wheel-markov.md). In the fair input, let L count selections and E count defects. For each state keep the lexicographic maximum of (G,L) with G=L−2E. To select bit b in state (c,e), representing previous bit c and next expected gap bit e, add (1−2[(b xor c) != e],1) and move to (b,1−e). Skipping leaves the state and score unchanged.

Order the states by 2c+e. The following transfer matrix for 00110 has rows for start states and columns for end states. Entries encode (G,L) as 1000G+L, only to display this small matrix.
```
 4004   1003  2002  3003
 3005      4  1003  2004
 2004   -997     2  1003
 5005   2004  3003  4004
```
Every row is a pair-valued translate of the first. Hence after this block the normalized score vector is always v=((0,0),(-3,-1),(-2,-2),(-1,-1)), irrespective of earlier scores. The complementary reset 11001 gives v with the color names switched. For all sufficiently small nonnegative eta the same statement holds in scalar scoring G+eta L, because the transfer for a fixed five-letter word is a finite maximum of affine functions.

Start just after a reset, and stop at the first subsequent occurrence of either reset **wholly inside the fresh letters**. From a normalized reset vector the cycle length T and its score increment have identical conditional law for both starting reset types, by color complement symmetry, and fresh letters are independent. This is a regenerative expression for the long-run score, with mean cycle length 21. For example, lump prefix lengths by complement. The expected waits at prefix lengths 0 through 4 are 21,20,18,16,10, from prefix transition rules (0 -> 1; 1 -> 2 or 1; 2 -> 2 or 3; 3 -> 1 or 4; 4 -> stop or 2). The wait has a geometric tail, because each fresh disjoint block of five is a reset with probability 1/16.

Let L_* be the selection increment of the lexicographically maximal scalar-primary optimizer at the end of a cycle (including its normalized initial scores). The right derivative at eta=0 of the optimal long-run G+eta L rate is E[L_*]/21, by this renewal formula and dominated convergence: every candidate affine slope is between -2 and T. By convex duality this derivative is the largest retained density on the G=1/2 face. Since the support at defect price 2 is 1/2, the far endpoint is exactly (E[L_*]−10.5)/42. This expression, with an exponential stopping tail and exact integer recurrence, specifies the endpoint to arbitrary precision.

## Reproducible integer certificate

Keep the map (longest suffix which is a proper reset prefix, normalized four-score vector) -> (number of strings, total accumulated L increment). Start with the empty prefix and v, count 1 and increment 0. On appending each possible bit, first apply the skip/select recurrence. Subtract the lex maximum pair from the updated vector, and add its L component times the string count to the total accumulated increment. Then update the reset-prefix state. At a reset, add the new count and total to the stopped bank instead of carrying the state. Scale previously stopped totals by two at each subsequent depth, and count the stopped length weighted by the same string counts. A concrete implementation may encode the pair by 4096G+L through depth 200 since all compared L differences are less than 4096; use exact integers for string counts. Recover increments by using the nearest multiple of 4096 for G.

At depth 200 the three numerators over denominator 2^200 are:
```
Pr(T<=200) numerator: 1606926002978780427129093087366772206039071983971119427900856
E[L_*; T<=200] numerator: 28270840692212799130035214128224780329056164713777861672802006
E[T; T<=200] numerator: 33743084480902710086009861196798304344953502571800442767345508
```
If these divided values are a, b, c, the tail is enclosed by b−2(1−a)<=E[L_*]<=b+21−c. This gives the interval above. The full finite-wheel facet count can sit below this limiting endpoint, because derivatives at a corner need not commute with uniform convergence of support functions.
