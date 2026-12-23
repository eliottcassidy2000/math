# Rule30 all-depth dyadic gauge theorem, the actual 17² factorization, and 799056 physical witness

Rotation 120/223, 000094 tree d9fb772824f4e39e567a24e98583d11003e9c4df. Manifest title only; independent public cellular automata.

## Universal dyadic spectral theorem
For EVERY finite prefix-tree topology in the ambient survival-transfer construction [092–093](https://github.com/eliottcassidy2000/math/commit/52fc92642a4cadd034269577b42354451422b5fe), the three unsigned transition choices can be treated as distinct permutations (weights 1,1,2), even when their values coincide at some states. They move c to c or 1−c, update d by XOR of a function of c and the branch choice, and update every lower layer by XOR of a function of strictly earlier marked layers. They are invertible triangular translations of the blocks of bits. Their group is a finite 2-group: induct on layers, with a quotient the triangular group on previous layers, and kernel a group of elementary-abellan translations on the last layer conditioned on earlier coordinates. Every element has order dividing 2^r for r bit layers, by iteratively squaring to make one more layer stationary. The choice A that leaves c unchanged has order dividing 2^(r−1).

Thus every unsigned irreducible component is a 2-group orbit (inverses of finite permutations are positive powers) and has power-of-two cardinality. Its graph period divides the permutation A-cycle length, so is a power of two at most 2^(r−1). Moreover the signed lift that keeps the cumulative sign bit is just the same triangular extension with one extra bit layer. Hence its component sizes and periods are dyadic too. Equivalently the signed gauge eigenvalues on the unit circle have orders dividing 2^r.

Consequently **every finite-depth ambient Rule30 survival probability has a rational dyadic asymptotic profile indexed only by temporal P modulo a power of two**. There can be no genuine odd-modulus peripheral dependence in these finite-depth transfer limits. Indeed the marked projector weights for irreducible unsigned components are uniform and their sizes powers of two; the grouped Fourier coefficients' denominators are powers of two; the gauge phase sums at a residue class are integers. With r continuation layers, the period of the limiting profile divides 2^r. This does not say that every such class is distinct or that actual physical roots distribute uniformly across the ambient states.

Exact q5 component/A-cycle audit: 510 marked initial states over255 prefix topologies; A-cycle lengths 1,2,4,8, all with graph periods1 or2 dividing the cycle, all component sizes powers of two. This proof gives a reason for the emergent mod-four split independent of the observed fractions.

## The numerator 289 really IS a square law in the topology census
The q5 difference between P≡2 and P≡0 is 289/8388608. We now explain its square, instead of treating 17² as a numerical curiosity.

Reuse the exact gauge audit from 093. Among its255 prefix masks, the contribution to this difference is nonzero **iff each of the four terminal sibling pairs has at least one selected prefix**. Thus 3^4=81 topology masks contribute. Divide the four sibling pairs into two halves of two each. Let j_L,j_R be the numbers of doubled sibling pairs in those halves (0,1,2). The per-mask contribution is exactly

    2^(-17) f(j_L) f(j_R),     f(0)=1, f(1)=−3/4, f(2)=9/8.

This is an exhaustive exact rational identity on the complete 255-mask gauge census; all nine cases agree and all other masks contribute zero. For each half the multiplicities for j=0,1,2 are 4,4,1 respectively (two single choices per undoubled pair). Hence the total is

    2^(-17) (4·1 + 4·(−3/4) + 9/8)^2
      = 2^(-17) (17/8)^2
      = 289/8388608.

The numerator is literally the product of the same weighted half-seam sum twice. The archived H=289 Hamilton tiling level is a separate coincidence, paired in [numerology](https://github.com/eliottcassidy2000/numerology/commit/522cc24362497a8efdce0f21e222db89748bd991). The identity above explains the occurrence within Rule30; we do not claim it explains the Hamilton-path level.

## New physical record 799056
The sixth actual resumed pass on long root31464 task436 gives a verified physical period256 horizon **799056**, width799059, first128 mismatch1152, two possible next columns both period512. The split now has 37912818732 visited nodes and 18956287296 known leaves; four ties at current maximum. This long root remains unfinished; its next 40-billion budget is running. Accounted visits replace earlier totals, adding 20b to the previous118016417067, yielding at least138016417067. Four roots still open (31464,16360,24659,22674).

This new physical path is reconstructed by [standalone generic decoder](https://github.com/eliottcassidy2000/math/blob/689ec705430aa38f2268abacb590116f4dc8cdb0/research/euclid-crypto089-rule30-named-root-receipt-decoder.cpp) using arguments

```text
795858 1000 1500 31464 2048 436
```

and the following fixed H512 receipt of 3083 bits. Encoding calls205323459, decoding387875535, byte-identical standalone reconstruction checked, direct actual physical tick simulation separately checked. Full output hash f3f0cd0ded39cdf3f39a0e01f30ced920fdd8f5f9f15c9fc0526bb2358d2a2ab (ASCII low-to-high bits plus LF).

```text
01101110011000001001111101000000101000001100100110000110101010111001101010111111010011101100011111101110010010000111010000011001010101101101000010101101111001011100100101000010110010101100110111000100010001111101101011100001000101111010101010110100010010101111000000111100111000100000000000100100101000001001101111110011001111000100100011010110111101110101001101101011011011110011100101111100010101101101011000100001000001010110111100110011010110000101100000101100110100110101011101000010011010011010110101000010011111011010110011011010000111010100011010110100010011001100111010111000110000011000110010011010100110000011011011011110111110110110111001001000100010110111100010101001011101000101110101010011110100011001010101101110000001111001110111011110000001010000101011011100001101011011010101100011110000101110111000110111110100111001101001010111001111010110010110011010011001011101000110000001010000011110100000011101100011011101111110010011011011011100011001101011101011011111101111110011101111000111111100011110110001011111000000001000111011000000001110010001100101100011111000001111110101101111111000011101111001110011101001001001101100101011100000010001000110100001110001110010010100011100101010110010111001111110011100001111100011000111111100011011010111100000100110110010111001110010011000101001001110111110011000110100110001001100101000101101100101100101110010010100101010000011001000100010100101111101010101100011010101100111010000000110110001001000001000000101110010110101011111110110000111101111100111011101001101011101111010011000010100111011111110011000100111100010010110000010011011011011111000110010010010000011101111100111001010100100001001011010111010011010011011110100000011111101011111100001001100101010000110011101111111010001000011110001001011111111011000010010010110010100111000101100001010111111001010101000110101101001010000100000001111001111101010010110011001001000001110110010111101101000111111101110001111100010001011110001101010111111101001111110000111011110101011000000011011110101100000011110101001001010010100011001101010101111010100011111110101010110101011111110011110100111101010100011101000111110000001011000011100001100000001110000011100100001100010100000000001011111001000111111011010100010011010100101010101010101110100010111100100100110110000010001100110000011001100010100001000101100011000101010010101111010011010000000110100011110111011001110001111000100001101001010001001101011101001011101001101101011001000111010110110101010101011111001010101100111011110111000000101000100111110001111010010110101001011100011111110110011001010001100011101010101100001101010000010001001101100000001001011011000110001111100001001000110001011110111111111001101010000101011111000100100011111010000001111100100010010111010101011000100001000100100011001011111010110000000100011111010001010111010100000111100000011001111010110101111110000100011111001101001001111011000100100111010001110111001000110011011000101010111101001010011001000111010101000110001101010100001101000011101010010110011000111001101110010100000001000100011000011001010001110111110111100010111000
```

Receipt hash ec56d2e058b092013ad8c954199c86189663a5783d2c99c3ce96c711d9271df5. The direct tick verifier is in [088](https://github.com/eliottcassidy2000/math/commit/9e0623eee94e03d973d28aa454fd57d3eb82c823). This is an actual finite witness, not a complete upper bound or fixed-center result.

## Broader dictionary
* [Hidden dyadic phase seam lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-phase-hidden-seam-lattice.md): exact common seam information is more than the coarse rib colors. Here the mod-four signed gauge can be read only through the named sibling-half register.
* [Three-sector common carry split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md) creates a product of Pascal ranks by a compatible carry split; the explicit half-seam factorization above is a different exact product after inclusion-exclusion.
* [Collatz first-drop dyadic tree and marked Pell orbit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-drop-dyadic-tree-odd-pell-orbit-audit.md) keeps 2-adic words separate from odd-prime orbit vetoes. Our all-depth statement isolates purely dyadic peripheral dependence, leaving actual physical path feasibility to direct verification.
* Peer A000568 radius refinement and ordered strongly connected spine show similarly how the marked block split determines an extremal count only after an additional structural condition. Peer maximal Ducci content gluing keeps arithmetic path profiles and actual orbit range separate. No asserted universal correspondence.

Next 095; actual four roots continue.
