# A 20-site fourth unit and 44-site fifth unit from overlapping products

The [primitive fourth-unit gadget](https://github.com/eliottcassidy2000/math/blob/6f2df5f46b44fb8bdd07ef34c2182ca466fbfb64/research/fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md) uses 46 sites with neutral Thue–Morse starting blocks. The [nonic construction](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md) uses two copies of that fourth-grade mechanism to make a fifth unit. If the incoming signs can be reserved before refitting, overlapping products give smaller primitives:
```
grade 4: 20 sites in a 62-site window
grade 5: 44 sites in a 105-site window
```
These are exact distinct-site unit switches, not certified switches of an already rounded or neutral-block suffix. No smallest-support claim is made.

Write P_S(z)=product_(a in S)(z^a−1). If k=|S|, every binomial moment below k vanishes, and the k-th binomial moment is product S. The shifts in each product below have distinct subset sums, so coefficients start in {0,−1,+1}. For the difference of the two products, shift their footprints so that every overlap has the **same** sign and therefore disappears rather than doubling a coefficient.

* Grade four: products 4200 and 4199 come from shifts (1,10,15,28) and (1,13,17,19). Use P_(1,10,15,28)−z^11 P_(1,13,17,19). Six same-sign overlaps disappear.
* Grade five: products 174097 and 174096 come from shifts (1,11,17,19,49) and (1,9,24,26,31). Use P_(1,11,17,19,49)−z^13 P_(1,9,24,26,31). Ten same-sign overlaps disappear.

The explicit switches, with sites zero-indexed, are
```
degree 4:
add  0,12,16,24,30,38,42,48,54,60
drop 1,10,15,26,31,39,41,47,53,61

degree 5:
add  1,11,13,17,19,23,29,31,38,40,45,46,53,61,63,67,70,73,85,95,97,103
drop 0,12,14,18,20,22,28,30,36,39,44,50,54,60,64,66,71,72,86,94,96,104
```
Expanding (1+X)^i at these sites gives the exact jets (0,0,0,0,1) and (0,0,0,0,0,1). Translated copies preserve the first nonzero grade and dilations by f multiply it by f^k. These can therefore replace larger primitives in a [reserve/refit bank in a slab](https://github.com/eliottcassidy2000/abstract-structures/blob/8c0781795f28464412d539d2409ad46e2017ed56/abstract-concepts/reserve-refit-round-exact-slab-quotas-and-multiplicity.md), initializing precisely the drop sites as selected. The remaining proof step for using them in the existing no-reserve witnesses is finding their prescribed orientations already present on the rounded board.
