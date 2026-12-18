# Exact heterogeneous alphabets and weighted costs for noisy sparse-face reports

[Shannon's equal-alphabet result](https://github.com/eliottcassidy2000/abstract-structures/blob/59751dded6332864789ef12f4eec119343ab0c4e/abstract-concepts/gilbreath-noisy-sparse-face-moment-code.md) has an exact heterogeneous and correlated-erasure version. Let b=min(d,2s+1) be the clean sparse-face packing exponent. Fix n rows, a family E of possible flagged-erasure sets and an allowance t of adversarial wrong whole reports outside the erased positions. Write S for any survivor set obtained by removing an allowed erasure set and up to 2t additional rows. Then the attainable vectors of row-alphabet exponents x_i≥0 (meaning alphabet size O(T^x_i)) are **exactly**
```
Σ_(i∈S) x_i ≥ b for every such S.
```
Character orders can be pairwise coprime and odd. The corresponding bound on minimum weighted bit cost is the linear program on this polyhedron, times log T in the chosen logarithm base. Constant alphabets at x_i=0 may be ignored in exponent accounting. This is not a statement about the magnitude of selecting auxiliary primes.

**Necessity.** In each survivor set the joint linear report must separate yes from no, since a disagreement supported outside S can be hidden by the indicated erasures and by splitting the remaining at most 2t disagreements between two competing words. The smaller-simplex difference argument in the cited note makes the survivor report injective on Θ(T^b) marks. Thus its product alphabet is Ω(T^b). The argument permits nuisance-visible rows by holding those coordinates fixed.

**Sufficiency.** Pack the b moments, or b original coordinates when b=d, into the same single bounded integer E(x)∈[0,C T^b) as in Shannon's clean proof. For each slot choose a distinct odd prime clock in [C' T^x_i,C'' T^x_i], with constants depending only on the fixed bank and the moment range; for x_i=0 choose sufficiently large distinct fixed primes. Any survivor product is >C T^b, so its residues determine E by CRT. Use odd-order Kummer selection to realize the fixed linear form modulo each clock with all nuisance killed. This makes every yes/no pair disagree beyond every allowed erasure set on strictly more than 2t rows. It is a direct sufficiency proof for the whole exponent polyhedron, not just the diagonal x_1=...=x_n. Capped slot exponents can be added as extra linear constraints.

## A closed form for arbitrary faults of fixed cardinality

Suppose instead any f erasures are allowed, set r=2t+f<n, and let c_1≤...≤c_n be the prices per unit log alphabet. Then the lowest total price exponent is exactly
```
b · min_(r<j≤n) (c_1+...+c_j)/(j−r).
```
Use a minimizing number j of the cheapest rows, all with exponent b/(j−r), and give the other rows exponent zero. Thus equally sized active alphabets are optimal for this pricing problem, although the number of active slots need not be all n.

To prove the lower bound, write N(y)=# {i:x_i>y}. The sum of the n−r smallest x_i equals the integral of (N(y)−r)_+ dy: at each level remove the r largest coordinates. The priced sum is the integral of Σ_{i:x_i>y} c_i dy, which is at least the displayed minimum ratio times the previous integral, since any j active slots cost at least the j cheapest prices. Feasibility forces the first integral to be at least b. This proves both optimality and a structural equality test: almost every paid level with more than r active slots must realize a minimizing cheapest-set pattern. With strictly positive prices no optimum wastes a tier on at most r slots.

For instance, four pins, at most one positive excess, six slots and one lie give b=3 and r=2. At prices (1,1,1,10,10,10), the equal-alphabet design costs 24.75 log T at leading order. Three full cubic reports in the cheap slots, with the others unused, cost only 9 log T and are optimal. If every price is equal, use all six slots and recover Shannon’s exponent 3/4 per alphabet. These are wheel decision/readout statements, not prime-run assertions.
