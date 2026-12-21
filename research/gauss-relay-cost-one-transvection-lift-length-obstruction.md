# Cost-one return paths must be long before they can cancel a transvection's p-th power

The [reductive shadow](euler-relay-zero-cost-components-reductive-shadow.md) sends the actual relay group to the product of field SL blocks. [Littlewood's obstruction](littlewood-relay-reductive-shadow-lifting-obstruction.md) rules out a section at p≥5 if a nonsingleton height≥2 chamber has no round trip costing one. A cost-one trip also fails to help unless it has enough steps.

Let α be such a chamber, of height h≥2, and consider a field transvection in α with identity in every other reductive chamber. In the condensed network, allow a directed edge β→γ whenever its shortest-path ideal is nonzero, and give it its shortest-ascent cost D_βγ. This uses every available block, not only the original arrows. A *cost-one excursion* is a walk leaving α and returning to α with total such cost one, with consecutive chambers distinct. Then:

**If every cost-one excursion has at most p−3 cross-chamber steps, the field transvection has no order-p lift.** In particular the field quotient does not split in any two-chamber network of this type, even with reciprocal cost exactly one. More generally, with m condensed chambers, no field section exists for p>2m+1 if any nonsingleton chamber has height≥2. If all nonsingleton chambers have height one, the direct internal field blocks do give a section.

## Calculation mod p² on the marked diagonal

Write a proposed lift g=1+N as an endomorphism of the mixed-height direct sum. The α diagonal of N reduces to a rank-one nilpotent U with U²=0; every other diagonal block reduces to zero because the quotient element is supported only at α. Mod p the cross-chamber entries are triangular in a zero-cost topological order. Hence for the α diagonal the terms pN^j for 2≤j<p vanish mod p²: a zero-cost walk returning to α cannot leave α, and U^j=0. The binomial p-th power therefore has α diagonal
```
(g^p−1)_αα ≡ pU + (N^p)_αα mod p².
```

For walks wholly within α, terms with no p-correction vanish by U²=0, and a term with exactly one p-correction has the remaining p−1 copies of U in two consecutive runs, so it vanishes as well for p≥5. For a walk leaving α and coming back, cost at least two vanishes outright. Cost exactly one has no budget for any diagonal p-correction. Thus it cannot use diagonal steps in the other chambers. It can use at most one diagonal step in α before departure and one after return, again by U²=0. There cannot be two excursions, since every excursion has positive cost. Therefore a surviving length-p term in N^p requires at least p−2 cross-chamber steps, ruled out by hypothesis. The remaining pU is nonzero because h≥2.

These valuations remain valid with height-one intermediate slots: integer lifts compute the endpoint block modulo its own height since every upward entry has the required divisibility, and a change of an integer representative at an intermediate row is killed on further transport. An excursion has one positive edge and zero-cost portions on its two sides. Each portion has at most m−1 edges because the zero-cost condensation is acyclic. Thus the cross count is at most 2m−1, giving the stated sufficient general bound. With just two chambers an excursion can use only the two opposite edges, since an additional return would pay positive cost again.

This is a word-length obstruction, not just an endpoint-ideal obstruction. A one-digit return can be present and still lack enough distinct transport steps to affect a p-th power. No claim is made that a sufficiently long cost-one route is enough to produce a lift or a section.
