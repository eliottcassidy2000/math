# The exact named triangle changes under a Gram-neutral even-cycle reversal

**Proved.** Take a named directed cycle of length (m=2k≡2mod4) with (k≥3) in an (n)-site tournament. Suppose reversing just its cycle arcs preserves the full named skew Gram. Let (e) be the number of exterior vertices with opposite contacts to the two parity shores, and put (u=n-m-e). Exactly (m(k-1+e)) named triples change their cyclic/transitive status, half in each direction. Moreover the support of the change determines the core chord chart up to one global chord sign, and the sign of each change resolves that ambiguity. This sharpens the observation following [the named Hamilton/triple equivalence](https://github.com/eliottcassidy2000/each-problem/commit/70966f3b5a88a3de61cceb8351e0ecd2a5c063): the Gram does not give this marked change, even when the Hamilton count ties.

Use [the Gram-neutral cycle classification](https://github.com/eliottcassidy2000/each-problem/commit/d7e9cc28f57d4baa0f9f447f5025b6bb4b4d924d): unchanged chords are (S_{i,i+d}=(-1)^i c_d), with (c_{m-d}=-(-1)^d c_d), and each exterior contact is constant on each parity shore.

* A triple containing two flipped arcs consists of three consecutive cycle sites. The two directions of that length-two path have opposite cyclic status at any fixed chord, so all (m) such triples toggle.
* A triple containing only flipped core arc (i	o i+1) and third core site (i+d), (3≤d≤m-2), toggles iff its two unchanged arcs make an oriented length-two path between the flipped endpoints. Equivalently (c_d=c_{d-1}). The involution (dmapsto m+1-d) complements this test: the two transformed signs have opposite relative sign by the chord reflection relation. It has no fixed point and pairs the (m-4) eligible offsets, so exactly (k-2) offsets toggle for each of the (m) flipped arcs.
* An exterior vertex yields all (m) toggles through consecutive cycle pairs exactly when its parity contacts are opposite. A triple with zero flipped arcs never toggles.

The total is (m+m(k-2)+me), and gains equal losses since reversal of a directed cycle preserves every score, hence the total number of transitive triples (sum_vinom{d^+(v)}2).

## What the change log recovers

The unsigned change through ((0,1,d)) supplies every consecutive equality bit in the chord list (c_2,ldots,c_{m-2}). Thus it recovers the list up to its initial sign and detects which exterior vertices are mixed. The signed change on ((0,1,2)) is (c_2) itself with the convention “after minus before” for the cyclic indicator. At each mixed exterior vertex the sign of the change through ((0,1)) similarly tells which shore that vertex beats. A uniform exterior contact and all exterior–exterior arcs remain invisible, and are independently free. Consequently every attainable unsigned change log has (2^{1+(n-m)+inom{n-m}{2}}) labelled preimages for the fixed directed cycle, and every attainable signed log has (2^{u+inom{n-m}{2}}).

The [order-16 Hamilton-changing witness](https://github.com/eliottcassidy2000/math/commit/2090a2a578ea3123a3348463298751a8122bc867) has (m=14,e=2), hence 112 changed named triples, 56 in each direction. Direct enumeration of all chord choices at lengths 6, 10, 14 and 18 with one mixed exterior vertex gave equal gain/loss counts 9, 25, 49 and 81 respectively (340 completions). The proof itself has no order cutoff.

## Archive lenses

* [The mandatory triangle coefficient](https://github.com/eliottcassidy2000/math/commit/a5de3e65c58d8b4c4b33a2dfb978601448f0932e) separates a forced nonzero support from its sign; here just one signed core triangle resolves a global ambiguity left by all unsigned toggles.
* [The star-span versus Hamilton-only quotient](https://github.com/eliottcassidy2000/math/commit/0c97276f73690ce0661c8baa30eeb310c4c7e1cd) distinguishes the literal named register from a scalar path quotient. A tie in total H says nothing about the displayed change support.
* [The zero-loss flip census](https://github.com/eliottcassidy2000/math/commit/c38103dccdb333fe2a03f192ff855a203056cd95) treats gained and lost named paths separately. Here the equal total gains and losses of cyclic triples are exactly calculable even with a score-preserving cycle reversal.
