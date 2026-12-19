# The Frobenius-closed Petersen unit chart has no algebraic-integral point

The [finite algebraic specialization](petersen-one-algebraic-integer-all-bond-sums-units.md) makes every one of the 191 bond tests a unit in a single algebraic integer ring. It does not make its Frobenius iterates all units at once. Here is an exact separation, using the same marked polynomial column.

Let F_S(t) be the monic bond sums of that construction, and form
```
A = Z[t, F_S(t^n)^(-1) : S a root-free bond shore, n>=1].
```
There are commuting endomorphisms ψ_l(t)=t^l for all primes l: ψ_l sends a denominator at n to one at ln. They lift the corresponding residue Frobenius, by the freshman's dream on the polynomial generators and their inverses. No rational prime is inverted: all denominator polynomials are monic, hence nonzero in F_p[t], and the whole localization maps into F_p(t) for each p. The same marked test works over all those function fields and at every positive real t. This is a Frobenius-lift chart in this elementary ring sense, not a shtuka.

Nevertheless there is **no unital Z-algebra map from A to the ring of integers of any number field**, or even to the ring of all algebraic integers. In the explicit Petersen labeling, the singleton {4} is a bond shore with charge t, so the image θ of t must be a unit. The edge {0,1} is a bond shore (delete its endpoints and the remaining graph is connected), with charge 1+t². At any prime ideal above 2 in a number field containing θ, its residue has finite multiplicative order d. The required denominator F_{01}(θ^d)=1+θ^(2d) then vanishes at that prime, contradicting invertibility. A map to all algebraic integers would already use a single number field Q(θ): each denominator inverse belongs to Q(θ) and is integral by assumption. This proves the stronger statement too.

The same argument applies to any integer column with a monomial singleton forcing t to be a unit and any root-free bond F with |F(1)|>1: choose a residue characteristic dividing F(1) and use the order of t in the finite residue field. It is compatible with Skolem's theorem and with finite specialization: each *finite* set of these primitive denominators can be made units in some number field. The failure is imposing **the entire orbit of denominators in one finite arithmetic frame**. The function-field comparison sees no collapse, and positive real specializations see none either; the obstruction comes from the actual finite residue orders of an integral address.
