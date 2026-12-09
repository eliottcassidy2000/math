# The added period 20, six distinguished Mathieu duads, and six mod-19 three-cycles

2026-12-09. Combines the [Mathieu complementary-half result](../monster_11_mathieu_four_labels_20261208/README.md), [aliquot reflection at 20](../aliquot_reflection_six_golden_rails_20261206/README.md), [aliquot 220/820 ledger](https://github.com/eliottcassidy2000/math/tree/174f51a03e143d370bcea446d2380c8fdb6c1aaa/05-knowledge/results/aliquot_20p_exact_return_search_20261209), and [six-step mod-19 Collatz clocks](../collatz_19_tournament_six_seven_gate_20261208/README.md). These are different group actions; the new dictionary specifies what can be matched.

## 1. Period 20 is an order-divisibility comparison, not an element order

For a finite group G use the binary-period set {n≥1 : 2^n−1 divides |G|}. The [ATLAS Baby Monster order](https://brauer.maths.qmul.ac.uk/Atlas/spor/B/) gives precisely {1,2,3,4,5,6,8,10,12}; the [ATLAS Monster order](https://brauer.maths.qmul.ac.uk/Atlas/spor/M/) adds only 20. The replay is complete because 2^n−1 cannot exceed the order. The new period is carried by 41:
\[
2^{20}-1=3\cdot 5^2\cdot11\cdot31\cdot41,\qquad
\Phi_{20}(2)=205=5\cdot41.
\]
Here 5 is old and 41 has order 20 for doubling. Of the additional Monster primes 29,41,59,71, their respective doubling orders are 28,20,58,35. The other possibilities are blocked already by an absent prime in a proper divisor of the exponent (127 for 28 and 35; 233 in 2^29−1 for 58). This explains the positive role of 41 and why other new primes don't automatically give periods. It does not assert these are the element orders of either group.

The old aliquot observation uses 41 for another exact reason. Since σ(20)=42, one has σ(20p)=42(p+1) when p is prime and p∤20. Thus p=41 is the unique such multiplier with σ(20p)=σ(20)^2: σ(820)=1764 and s(820)=944. Also s(20)=22, with its old reflection reading 18. The primitive-divisor condition and the divisor-sum condition pick the same prime independently. There is no implication between them.

## 2. The marked duad explains twelve rather than merely recording it

Use the 6×6 Paley conference matrix C indexed by P¹(F5): diagonal zero, entries involving infinity off its diagonal equal to one, and finite off-diagonal entries the quadratic character of the difference. It is symmetric and C²=5I, by the elementary quadratic-character sum (or direct multiplication). The ternary code words (x,xC) mod 3 give the extended ternary Golay model of the Witt hexads as weight-six supports; direct enumeration in the replay also verifies all 792 pentads occur exactly once. The involution σ that exchanges the two halves is a code support automorphism: (xC,−x) is again a word, since C²=−I over F3. Thus σ has six duads, one at each coordinate pair.

A hexad is sent to its complement iff it meets each duad once. In such a word let S be the indices where x≠0. If |S|=1 then the conference row has zeros exactly at that index, so the hexad consists of that site in the first half and all five opposite sites in the second. Its complement supplies the opposite choice. There are no size-two S: the off-diagonal coefficient forces a nonzero entry of xC on one of the same indices. No size-three S is possible either: the 3×3 principal matrix has determinant 2 C_ij C_jk C_ki≠0 mod 3, so xC cannot vanish on all three. Complement handles sizes four and five, and invertibility excludes zero and six.

Hence there are exactly twelve complemented hexads, or **one pair per duad**. The correspondence is not merely a numbering. The unordered half-partition is intrinsic to this involution in the given Witt model: it is the unique pair of opposite transversals whose intersection sizes with every complemented hexad are 1 or 5. In the binary transversal chart the twelve hexads are the six unit masks and their complements. A nonconstant mask has a distance other than 1 or 5 to at least one unit mask, by taking an index inside or outside its support. Hence only the two constant masks give the specified half-partition. Each hexad then singles out its exceptional duad using the minority half. This yields explicitly an equivariant bijection between six complement pairs and six duads under the involution's centralizer. See also [Bray et al., Decoding M12](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf) for the Mathieu/Golay background.

## 3. Same six labels, different fibre and different action

In the shortcut convention E(x)=x/2 and O(x)=(3x+1)/2, modulo 19 the six-step maps are E^6(x)=11x and O^6(x)=x. Indeed 2^(-6)=11 has order 3, while O(x)+1=11(x+1) and 11^6=1. The multiplier 11 fixes the zero address and partitions the remaining eighteen into six triples. One may mark them by the cyclic quotient F19×/<11>, with 2 a generator of F19×. Both maps induce the identity on the six quotient labels.

One can match the six marked quotient labels to the six duads to compare the two lifts. The Mathieu lift retains a two-choice complement bit; the mod-19 lift retains a three-choice position in a triple. A two-sheet lift of the six labels cannot detect the distinction by the actual permutation: an order-three map that fixes the base acts trivially on every two-element fibre. Thus even keeping all twelve complemented hexads is not a faithful replacement for the phase. A marked combined ledger can keep both as six fibres of 2×3 states, with independent sheet flip and phase rotation, but this is a product construction, not a native identity between the group actions. Finally the legal integer source cylinders for E^6 and O^6 are 0 and −1 mod64 respectively; the maps are compared at common residues modulo 19, not as two possible histories of the same integer.

The useful common structure is the quotient losing a fibre coordinate. Complement explains the binary choice; the affine order at 19 explains the ternary one. Neither explains period 20 without bringing in the entirely different group-order predicate.
