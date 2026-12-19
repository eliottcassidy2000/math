# Joint ternary and seven-adic divisibility of all return clocks is independent

Combine the [three ternary clocks](https://github.com/eliottcassidy2000/math/blob/22090fd26ca76b3dfc21e3f65f9eccf93ee10b11/research/euler-chan-pak-uniform-return-ternary-lift-law.md) with the [three seven-adic clocks](https://github.com/eliottcassidy2000/math/blob/bafd5df86fb2f312563fb8b842a6455bd18ccb0e/research/chan-pak-uniform-return-mixed-seven-adic-branch-splitting.md). Let f_s be the vector of the three uniform return counts II, IP, PP after removing the common factor 49. As s ranges over positive return lengths, the **entire ternary valuation vector is independent of the entire seven-adic valuation vector**, in natural density. This holds at every finite choice of cutoffs, jointly across the three skew choices, even though the two clocks have a common factor of three in their index periods.

## The only shared clock digit

For any finite ternary precision r, the vector read modulo 3^r is periodic with period dividing 13·3^(r−1), since T^13 is the identity mod 3 and its powers lift by the binomial theorem. Dividing the mixed and Paley sequences by their forced ternary factors merely changes the chosen precision or the initial state. For any finite seven-adic precision k, a common period is 48·7^(k−1). These two periods have gcd either 1 or 3, so the only potential correlation is through s mod 3.

We claim **every joint seven-adic event** has exactly the same count in each of the three buckets of s mod 3, on its common modulus 48·7^(k−1). It suffices by inclusion–exclusion to consider intersections of threshold events 7^a | f_s(type).

1. Each of the three clocks has four initial zero phases in each bucket. Of these four, three are simple and one is singular. In the equal-skew clocks the latter dies mod 49; in the mixed clock it gives a whole phase mod 49 and two root branches thereafter. Thus one-clock threshold counts are equal in the three buckets at every precision.
2. No two clocks vanish simultaneously mod 49, by the exact joint mod-49 audit. Hence intersections with two high thresholds are empty.
3. Mod seven, the only shared phases are II–IP at s≡15,31,47 mod 48 and IP–PP at s≡3,19,35 mod 48. Each triple has one phase per residue mod 3, and each shared phase is simple in both relevant clocks. Thus a high threshold on either member of the pair leaves one equally weighted lifted branch in each bucket; both low thresholds likewise have equal bucket counts.
4. The II and PP mod-seven roots are disjoint, so a triple intersection of positive thresholds is empty.

Any finite seven-adic valuation pattern, including exact low valuations and exclusions, is a Boolean combination of these intersections and inherits equality across the buckets. When the gcd is three, CRT is uniform on matching buckets; thus the proportion of that seven-adic event conditioned on *any* ternary event is its unconditional proportion. This proves independence of all finite reads, hence of the valuation vectors in the resulting limiting probability law. In particular, for any selected type, all joint ternary–seven divisibility densities factor exactly; one does not multiply periods without checking their common digit.

This is a law of divisibility along a deterministic return sequence. It does not assert that either valuation vector is independent across the three skew types, and there is no prime-cofactor conclusion.
