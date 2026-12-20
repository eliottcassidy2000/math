# Candidate certification is cheaper than search in the elliptic interval code

[The reading census](https://github.com/eliottcassidy2000/math/blob/573a0df37fe2acdcacd3758e367f5ded1b7c468e/research/erdos-elliptic-level11-signed-interval-isometry-and-read-budgets.md) distinguishes adaptive identification from fixed identification, and gives exact fixed identification budgets with one wrong physical read. A different primitive reconstructs only whether a *specified candidate* is correct. Its exact price depends on the candidate's length.

Use the code of cyclic intervals of lengths m−1,m,m+1 on 2m sites, m≥3. Allow fresh physical copies of each site and at most one erroneous answer in the entire audit. To certify a specified candidate, the exact noiseless worst-case cost is **4** if its length is m and **3** otherwise. With one error the shortest *truthful accepting transcript* is **8** if its length is m and **6** otherwise. The fixed worst-case costs for deciding equality under one error are **12** and **9**, respectively. They apply when sufficient physical copies exist. Through the signed coordinate isometry, the same results apply to the corner.

## Middle length

A length-m interval has four one-bit neighbors, by adding or deleting one endpoint. The two inside and two outside boundary sites must all be marked, and pinning them determines the interval. This proves the noiseless price. For a truthful accepting transcript with one allowed error, each named neighbor must differ in at least two reads; otherwise one lie can simulate the truthful transcript. Hence read each of the four marks twice, meeting that accepting bound. For fixed worst-case equality decisions, the one-error balls of the candidate and of every neighbor must be disjoint, requiring three copies of each mark. Conversely those choices correct one lie by majority.

## Short length

A length-(m−1) interval has two named one-bit additions, so its two outside boundary zeros are mandatory. They are antipodal. If both are fixed at zero, the only compatible intervals are the candidate and the entirely opposite interval of length m−1. For the latter competitor, at least one further (noiseless) or two further (truthful one-error) distinguishing reads are necessary and sufficient. This proves 3 and 6. The long case is its complement.

For the fixed one-error problem the two outside zeros each require three readings. The opposite competitor agrees on both, so it needs at least three additional reads as well. Thus the exact fixed worst-case cost is **9** for the short or long candidate. Repeating any one distinguishing third coordinate three times attains this. All these bounds are certificate statements, not a solution of the full adaptive identification problem.

For the 20-site elliptic code, the candidates are lengths 9, 10 and 11, and the truthful accepting counts are 6, 8 and 6. The seven independent unrestricted bits on the full-translation optimum board add 7 read locations noiselessly or 14 reads to a truthful one-error accepting transcript. This follows because each independent bit supplies a one-bit competitor.
