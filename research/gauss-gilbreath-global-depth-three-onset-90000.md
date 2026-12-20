# Full depth-three wheel transfer starts by 90,000

For the depth-three cap-nine wheel of positive multiples of 3, let L(p) be the maximum half-gap displacement and N(p) the maximum cell count after removing multiples of p. For every integer p≥90,000 coprime to 105,
```
L(p+105)−L(p) = 105 H(p mod 105),
N(p+105)−N(p) = 18 H(p mod 105).
```
This sharpens the [previous certified sufficient onset 300,000](lagrange-gilbreath-depth-three-global-explicit-wheel-onset.md). It does not claim 90,000 is the sharp onset.

The earlier proof used at most 213 crossing edges per record, bounding the confined pieces separately by 105 forbidden multiples each. Instead use the *global* seam bound before charging record intercepts:

* If there is one cyclic component on the path, its portion lies strictly between two mandatory multiples whose index gap is at most the confined coefficient, hence at most H.
* If there are two cyclic components, they are the two small components A then B. Apply the [global bridge bound](littlewood-gilbreath-cap-nine-global-bridge-span.md) from the first vertex in A through the last vertex in B: a bridge cannot skip a mandatory multiple shared by both. Pick the cut interval to put a skipped multiple on the side where it is not mandatory. The last mandatory A stop before the cut and first mandatory B stop after it bound this entire recurrent segment strictly, with index gap at most H.
* Edges of the two exterior tails (or of a completely acyclic route) form a simple path after erasing recurrent cycles, so their combined displacement is at most 9·70=630, by the known weighted condensation bound. For this particular estimate one may instead count their original edges: they are distinct coarse states, and are retained in any cycle erasure of the whole path.

Thus for p>630 the total displacement is strictly less than (H+1)p. An open interval of that length contains at most H+1 multiples of p, and each crossing edge jumps just one such multiple. The census gives H≤62, so **R=63** works uniformly. Inserting this in the earlier crossing-record proof leaves its endpoint transfer and short/long comparisons unchanged and gives intercept bounds
```
I_span  = 64 max(630,245) + 9·63                 = 40,887,
I_cells = 64 max(70,ceil((6·245+38·70)/35)) + 63 =  7,615.
```
The short/long comparison is valid from 70,980+245+ceil(67·70/6)=72,007. Beyond that each feasible record is affine on its residue class; p>2I_span and p>2I_cells·35/6 exclude every slope below the winner. The latter bounds are 81,774 and 88,841 2/3. Rounding up to 90,000 gives the stated onset uniformly across the 48 classes, without a larger lifted graph. Using R=H(q)+1 instead allows a smaller class-specific sufficient onset.

This is an exact finite-state wheel result. It neither asserts prime attainment nor treats the prime-2 wall.
