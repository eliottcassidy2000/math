# The ternary endpoint residue separates two identical logarithmic clocks

The [two logarithmic clocks](https://github.com/eliottcassidy2000/math/blob/6c03ba035a21159f869803f29c8ea001a4f6522c/research/collatz-two-phase-return-clock-temporal-and-odd.md) both read the same bare surplus o−k log₃2. The signed **endpoint modulo three** gives a different named fact: it reads the parity of the distance from the last odd source to the endpoint, even with k and o fixed. This adds a word-level filter, not a second independent random return-rate multiplier.

For a signed shortcut word w of length k with at least one odd letter, let t be the zero-based index of its final odd letter. The exact affine numerator gives
```
2^k x_k ≡ s·2^t  (mod 3),  hence x_k ≡ s(−1)^(k−t) (mod 3).
```
The earlier odd contributions and the seed term are multiples of three. In particular suffixes 10 and 01, appended to the **same formal prefix**, give opposite endpoint residues s and −s while preserving the duration and odd count. Their seed classes are different dyadic classes; the assertion is about the word on its admissible seeds, not both words from one seed.

The extra mark remains distinct even after supplying the entire leading-trit block: by [the common digit-block construction](https://github.com/eliottcassidy2000/math/blob/64ec0a4046cfdb1cacc29b6c595bf8c4c91783f0/research/collatz-all-parity-words-share-one-exact-ternary-digit-block.md), both admissible seeds can be found in the same high interval of length 2^k with identical exact leading ternary trits at all the sampled times. This separates the named modular endpoint from the two log clocks and from that digit record.

## This one residue cannot reduce the order of the formal ballot count

For large k, prescribe m=ceil(αk) odd letters in a prefix of length k−2, and take only those prefixes staying nonnegative in centered coordinates W_j=o_j−αj. Their fixed endpoint W_(k−2)=ceil(αk)−αk+2α lies in a compact positive interval, in fact between 1.26 and 2.27. Each of the two suffixes keeps the resulting full word nonnegative, even when it begins with a zero. The number of such prefixes is Ω(2^(θk)/k^(3/2)) with θ=H₂(α). For an elementary justification, rotate each length-(k−2) word of this fixed count immediately after a minimum of its centered partial sums; its total surplus is positive, so a rotation stays nonnegative. Every orbit of rotations has at most k members, and Stirling counts the fixed-count words as Θ(2^(θk)/sqrt(k)). This gives the bound without any independence assumption on residues.

Thus **each** of the two endpoint residues supports a family of the full scale of the [two-ended formal survivor bound](https://github.com/eliottcassidy2000/math/blob/224d9a275e8e6b8636f887831071253ee33e21c0/research/collatz-symmetric-curved-ballot-no-loglog-loss.md), with the same k, the same total odd count m+1, and the same leading-trit block. In a real short return one may know both seed and target residue labels, so the last gap parity can still be decisive for a particular named return. To improve the uniform occupancy exponent one needs stronger higher-suffix marks or information that links the words across visits on one orbit. Neither sign's escape is excluded.
