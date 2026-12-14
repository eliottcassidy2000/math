# An exact list-ambiguity metric for noisy controlled star curves

**Result.** Fix distinct-prime pairs (a,S−a) with common sum S, using the smaller coordinate a<S/2, and append the same superincreasing prime suffix to make rank t≥2. Choose every new prime larger than S plus the sum of the preceding suffix primes. For any two smaller coordinates a<b, the complete exact normalized center-cost curves satisfy

    || C_a − C_b ||∞ = (b−a)(t−1)/2^(t−1).

They are also pointwise ordered, with C_a≥C_b. Hence for any finite family whose smaller coordinates span W, the **exact** minimum uniform error at which a single observed curve can be consistent with all of them is W(t−1)/2^t. The midpoint of the two extreme curves realizes the threshold. It preserves the integer prime sum at center zero and all banks have the same rank. This extends [Erdős's two-bank exponential obstruction](https://github.com/eliottcassidy2000/math/blob/683ac0026d2659ae4f0a6a7404fd1a86be98efe1/research/mixed_prime_star_noisy_inverse_fourfold_improvement_and_exponential_obstruction_erdos_20261214.md) to an exact metric and arbitrarily large indistinguishable lists.

## Proof

Use the prefix-product residual formula for differences of curves at a common S. Let [c−u]_+ denote the hinge. The only changed one-sheet prefix contributes P(c)=[c−a]_+−[c−b]_+, between zero and b−a and equal to b−a at and after b. The difference of two-sheet subset products contributes

    B(c)=P(c)+[c−(S−a)]_+−[c−(S−b)]_+.

This is a nonnegative bump, supported on [a,S−a], bounded by b−a and equal to b−a at c=b. Beyond that two-sheet prefix, the shared suffix multiplies the bump by a sum of subset-product polynomials. Equivalently, in hinge coordinates it adds translates of B by sums of subsets of the suffix, with multiplicities at most t−2, exactly t−2 at shift zero. (When t=2 there are no translates.) Distinct suffix subset sums are farther apart than S: inspect the largest prime in their symmetric difference. Thus the interiors of the translated bumps do not overlap. The numerator of C_a−C_b is between zero and (b−a)(t−1), and the latter is achieved at c=b using P and the zero shift. Divide by 2^(t−1) for the metric. The midpoint and the necessary half-diameter bound prove the exact common-transcript radius.

## List examples and size

For S=120 the six smaller primes 7,11,13,17,19,23 pair with 113,109,107,103,101,97, respectively. For every t≥2, add the common suffix as above. An error radius 16(t−1)/2^t defeats exact recovery from the entire curve and leaves six possibilities, even when the rank and sum are supplied.

For any finite prime set P in [3,X], the unordered pairs with different entries take at most 2X integer sums. Thus some same-sum family has at least |P|(|P|−1)/(4X) members. The standard Chebyshev lower bound for the primes shows that such family sizes are unbounded as X grows. This is a worst-case list obstruction, not a lower bound on the decoding radius of a particular fixed-sequence bank.

## Three archive draws

- [Prouhet–Tarry–Escott and CRT Gram padding](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/shared_crt_gram_occupancy_lattice_padding_erdos_20261212.md) uses cancellation of moments to hide shape. Here equality of zeroth and first moments is exactly what keeps the translated two-sheet difference in a bounded interval.
- [Paley, Golay, and eta products](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/04-computation/experiments/m24_paley_golay_eta_20261018.py) distinguishes many code states by a constrained family of reads. This result computes a diameter and indistinguishability radius for a different code, with absolute errors in curve values rather than bit flips.
- [Kaprekar/Bott/Vitali archive](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/kaprekar_bott_vitali_s90be.out) suggests sorting by the exchanged extremes before comparing readouts. Here that order gives a single midpoint witness for the whole list, not one witness per pair.
