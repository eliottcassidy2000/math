# The seven-tap Fano deadline for arbitrary sorted degrees

[Hadamard's arithmetic-progression deadline](https://github.com/eliottcassidy2000/each-problem/blob/3d5e00b49315a2bca03fe5c8baa520e0dbd5f0e0/rh/witt-fano-three-channel-first-triangle-deadline.md) uses the [characteristic-two Fano chart](https://github.com/eliottcassidy2000/math/blob/675654227885489bc806ceb3e87009fe51fbd695/research/rh-witt-fano-pair-channel-characteristic-two-intrinsic.md). The exact deadline does not require evenly spaced degrees. [Euler independently obtained the same formula by reducing the 5,040 placements to six profiles](https://github.com/eliottcassidy2000/math/blob/5434edbda55502ca7a22cee5d8098b77a0907191/research/rh-witt-fano-arbitrary-spacings-universal-placement.md); this proof replaces that scan by two triangle-partner facts.

**Theorem.** For any sorted degree list (w_1≤···≤w_7), the greatest attainable first triangle weight in the seven-tap Fano chart is

    min(w_1+w_2+w_6, w_1+w_3+w_5, w_2+w_3+w_4).

There is a single placement that attains the expression for all nondecreasing weight lists. Hence every pair can fit before any incorrect triple term iff (w_6+w_7) is strictly below all three displayed sums. This is a common-degree grading statement for that chart; it does not rule out more channels, other path gradings, or a separate coefficient conversion.

## Three upper bounds

- The first four vertices must contain a triangle (the three outneighbors of each vertex form a cycle, so no four-set is transitive). Its sum is at most w_2+w_3+w_4.
- The pair of vertices in positions 1,2 lies in two directed triangles. At least one corresponding third vertex has rank at most 6. This gives w_1+w_2+w_6.
- Consider the triangle partner sets for the pairs (1,2) and (1,3). Both have size two and they cannot be equal. Hence at least one pair has a partner of rank at most 5, which gives w_1+w_3+w_5. To check the distinctness without a classification theorem, write the chart as Paley(7), arrows at differences 1,2,4. Translate position 1 to the field label 0. The partner sets for other field labels 1 through 6 are {3,5}, {3,6}, {1,2}, {5,6}, {1,4}, {2,4}. All are different.

## A universal extremal placement

In Paley labels take (0,1,2,4,6,3,5) for increasing weight rank. The directed triangle rank triples are

    126, 127, 135, 136, 145, 147, 234, 235, 246, 257, 347, 367, 456, 567.

Their coordinatewise minimal triples are exactly 126, 135 and 234. Every other triangle therefore has no smaller weight for **any** sorted degree list. This proves attainment, not just an upper bound depending on three competing placements. For an arithmetic progression the three sums all equal 3a+6δ, recovering the previous deadline. For unequal spacing, which constraint first binds can change without changing the best placement.

The proof keeps named triple sizes until taking the final minimum. It is the same separation between a fixed comparison chart and a genuinely adjustable physical alignment seen in the [two-prime rail gluing boundary](https://github.com/eliottcassidy2000/math/blob/87e8483240c28bd6322e79ffd1869782a9d15e12/research/rh-witt-two-prime-rails-sharp-perfectness-bound.md). The Fano calculation is finite and does not prove the global arithmetic estimate.
