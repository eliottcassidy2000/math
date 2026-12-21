# No seven-element shore at exact multiplicity six on an odd abelian clock

Apply [the universal odd-shore doubling rigidity](https://github.com/eliottcassidy2000/math/blob/428093b959aa71aa1a85056338f54a7caba5967e/research/gilbreath-crown-five-shore-frobenius-moment-obstruction.md#universal-odd-shore-rigidity-and-the-missing-order21-construction). For a binary disjoint exact-six translation crown with |A|=7, its centered A and complementary C are doubling-invariant, A generates G, and A⊆C. Augmentation gives N=|G|≡1 mod7 and |C|=(N+6)/7; in particular N≥43 and G has no 7-torsion.

For each nonzero doubling orbit of length k≤7, the element order divides 2^k−1. Excluding 7-torsion, the exact length options are:
- 2: order 3;
- 4: order 5 or 15;
- 5: order 31;
- 6: order 9;
- 7: order 127.
Length 3 is impossible, and length 1 is just zero, which can occur at most once.

Every partition of seven into these orbit lengths and at most one fixed point is now excluded:
- **7:** the orbit generates C127, but |C|=19 is not 0 or 1 mod7, as doubling invariance there requires.
- **5+2:** the two cyclic subgroups have coprime orders 31,3, so N=93≡2 mod7.
- **6+1:** G=C9, violating N≥43.
- **4+2+1:** one order-5 or order-15 generator and one order-3 generator give N≤45; the only possibilities are 15 and 45 (the 5-primary factor is cyclic of order 5 and the 3-rank is at most two). Neither satisfies both constraints: 15<43, and 45≡3 mod7.
- **2+2+2+1:** G is elementary abelian 3 of rank at most three, so N≤27.

Thus the first three odd-shore cases are existence at 3 (clock 7), existence at 5 (clock 21), and nonexistence at 7. This concerns exact multiplicity one less than the shore size and literal translations on odd abelian groups, not arbitrary rectangle decompositions or the infinite Gilbreath conjecture.
