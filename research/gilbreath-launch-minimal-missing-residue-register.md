# The exact residue register for future launches

Let A be an admissible tape of n distinct offsets, and suppose at most h new offsets will be added. Write M_p for the residues missing from A mod p in the same marked coordinate. The exact register for future admissibility queries stores M_p only when |M_p|≤h, for p≤n+h. Every other prime can be forgotten for this query budget. A batch B is rejected iff it covers one of the stored M_p. No replay of A is needed.

At one prime, this is the coarsest deterministic state for all batches of at most h residues. If |M_p|>h then every batch passes. Two different active missing sets are distinguished by querying the smaller one: for equal sizes choose either, and for unequal sizes use the smaller; this covers that set but not the other. An active set is also distinguished from an inactive one by querying it. Distinct integer offsets realizing a requested residue batch can always be chosen by using different lifts. For fixed n, nonempty missing sets have size at least max(1,p−n), so the report alphabet consists of these subsets up to size h, together with one inactive state if it is feasible.

## The depth-118 read

In [the launched tape](./gilbreath-fourteen-flip-depth-118-launch-translation.md), in the coordinate where the second rightmost label is zero, the exact records through four appends are

| first relevant for append budget | prime(s) | missing residues |
|---:|---|---|
|1|2,3,5,7,11,13,17,19,23,29,31|1,2,3,2,4,12,4,10,10,22,22, respectively|
|2|37|1,9|
|3|41|5,6,38|
|4|47|14,30,40,41|

All other primes through 123 have more than four missing residues (and p>123 cannot be covered by 123 labels). In particular the exact one-append admissibility test uses one residue exclusion at each prime through 31 and nothing else. The good residue fraction among all integer mark choices is 30,656,102,400/200,560,490,130. This is the measure of admissible *offset choices*, not of prime translations. A candidate new mark may be admissible without following the prescribed inverse grammar.

This registry complements [the singular-series calculation](./gilbreath-depth-118-launch-singular-series-ratio.md). For the actual 117→118 launch the old marks only translate, so their collision relations do not reshuffle. Each prime through 31 sees the extra mark land in an already occupied residue and contributes exactly p/(p−1). Their product is 200560490130/30656102400≈6.54227. Combining the proven total ratio interval (7.704,7.714) with that product places the net remaining-prime factor between 1.1775 and 1.1792. Large primes need a collision ledger for the singular-series value, even though they can be irrelevant for the yes/no append test. For that different query the given one-site tail only uses the marked row of differences against the old tape.
