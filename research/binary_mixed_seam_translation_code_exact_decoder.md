# Exact distance and pair decoder for a translated binary seam lift

This refines the [binary seam syndrome decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/597f63bf4531fadc0b4586c5b378bdaf1b7e8fd0/matrix-tournament/binary-seam-syndrome-decoder.md) under an explicit additional promise: the unknown legal lift is a global translate of a known legal lift on the same projected spaces. It assumes that the full mixed projected menu exists, including the disjoint large spaces. It neither constructs a mixed menu nor improves the error radius for unknown translation orbits.

Let W have dimension 2s over F2, q=2^s, with s≥2. The projected small spaces R_i are q spaces of dimension s, with pairwise intersection dimension one. The q/2+1 projected large spaces U_j, also dimension s, are disjoint off 0. The small spaces double-cover the remaining nonzero points. Given one legal system of row functionals l_i on R_i, translation by a∈W* changes row i to l_i+a|R_i. This stays legal because a has the same value from either side of an intersection.

## Exact weight distribution

The incidence equation is
```
Σ_i 1_Ri + 2 Σ_j 1_Uj = 2·1_W + 2q·δ_0.
```
The unnormalized Fourier transform sends 1_R to q·1_(R^⊥). Dividing by q leaves precisely the same equation on W*. The U_j annihilators are disjoint off 0 because any two large U_j span W. Consequently every nonzero translation is invisible in exactly two rows or in none. In particular the restriction map on all rows is injective, and the translation orbit contains q² distinct legal lifts. Its exact row Hamming weight enumerator relative to any codeword is
```
1 + [q(q−1)/2] z^(q−2) + [(q²+q−2)/2] z^q.
```
Indeed every pair of small annihilators meets in a line, whose unique nonzero vector is invisible in that pair and no other. This gives a bijection between unordered row pairs and translations at minimum distance. It is stronger than simply counting a sum of incidences.

## Sharp noise threshold and a quadratic pair decoder

The minimum distance is q−2. Thus the exact uniform joint guarantee for e row replacements and r row erasures is 2e+r<q−2. Necessity in the usual worst-case sense follows by using a pair of rows to find a pair of lifts at distance q−2, erasing up to r differences and splitting the rest between two possible transmitted words. Three correct rows determine the translation; two consistent rows in isolation always leave exactly two candidates.

To decode efficiently, subtract the baseline l_i from each unerased reading and consider all unordered pairs of available rows. Their two linear restriction equations either conflict on their named intersection, or leave an affine line of exactly two candidate translations in W*. Add one vote to each candidate from every consistent pair. A candidate agreeing with k rows receives exactly binom(k,2) votes, so a maximum vote determines the nearest translate under the stated guarantee. The pair solves can be precomputed or performed with binary linear algebra in O(q² poly(s)) operations. This avoids enumerating arbitrary legal lifts and does not use a fixed tie-break among different translation orbits.
