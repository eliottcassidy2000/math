# Three-sparse optimal binary probes: full coverage through rank 4083

[Gauss's degree-eight shortenings](slack_seminar_three_sparse_shortened_hamming_8_20261209/README.md) give complete coverage through rank 247. Primitive trinomials at degrees 9, 10 and 11 give all intervening ranks through 2036: take X⁹+X⁴+1, X¹⁰+X³+1, and X¹¹+X²+1. Their non-wrapping shifts give a basis on every shortened interval with the relevant degree. 

For degree 12, the [integer certificates](../../04-computation/slack_seminar_three_sparse_hamming_shortening_beyond_8_20261209.cjs) give 313 shortened lengths in [2049,4095], including **every** length 2049 through 2081. Hence all binary ranks 2–2069 attain the exact unrestricted distance-three length with three-sparse readings. Hundreds of additional ranks in the degree-twelve window also attain it. The missing rows of this finite search are not impossibilities.

## Boundary verification in a small quotient

Work with field polynomial 0x1053 and a primitive generator β=α^k. A checked trinomial f=1+X^a+X^b gives n−b independent non-wrapping shifts on the first n powers of β, by distinct leading indices. A slot can be added to a residual triple only when it has remaining capacity (initially three minus the count in these shifts). The residual triples must have zero sum of their field labels. To test whether they increase binary rank, reduce their monomials mod f, in a quotient of dimension only b: the kernel of reduction on degree <n is exactly the span of the non-wrapping shifts. The verifier checks all field operations, remaining capacities, and quotient independence. With b−12 residual rows the basis has dimension n−12, and distinct nonzero check columns ensure distance three. The Hamming length bound applies since n−1≥2048 cannot have redundancy only eleven.

The shortest degree-twelve seed used here has b=19. For n=2049, one can take (a,b,k)=(13,19,163); the seven residual triples are (i,i+3,2041+i) for i=0,…,6. This pulls the width of the boundary search down from thousands of slots to only a few dozen. The primitive-trinomial certificates for 9,10,11 are also replayed.


## Complete degree-twelve window

The first search above is superseded by the [complete degree-twelve replay](../../04-computation/slack_seminar_hamming_12_handoff_20261209/verify.cjs). It checks **all 2,047 lengths from 2049 to 4095**, with the data split into four neighboring JSON files. The largest seed degree is 100, so no residual rank test needs more than 100 binary columns. Seed and extra rows are certified as before; the replay checks every record and rejects any missing length. Thus **every binary rank 2 through 4083** reaches the unrestricted distance-three optimum with three-sparse readings. Since this uses finite witnesses, no assertion is made about every larger rank. Run `node 04-computation/slack_seminar_hamming_12_handoff_20261209/verify.cjs` from the repo root.
