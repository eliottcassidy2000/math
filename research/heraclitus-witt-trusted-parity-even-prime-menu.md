# A trusted parity plus an even-only prime menu gives a new feedback gap

Combine the [trusted determinant constraint](https://github.com/eliottcassidy2000/math/blob/69d3bf07a885f74ac3e0290bc2520bdbaf80e41f/research/heraclitus-determinant-trusted-syndrome-prime-checks.md) with [Kaczynski's even-only physical prime menu](https://github.com/eliottcassidy2000/absolute-shtuka/blob/807ba1f9539406edfbb7132223c69adedcd9d1b0/sources/split-witt-even-prime-menu-one-lie-optimal-checks.md). There are n native binary determinant flags, their total parity is known to be even by arithmetic compatibility, and each fresh prime probe must ask an even-weight parity. Allow at most one wrong report anywhere, with no erasures. For n≥3 put e=ceil(log₂ n). The exact extra budgets are

    feedback: e;
    fixed linear: e+1 if n=2^e−2, and e otherwise.

At n=2 the determinant is not recoverable with this menu, even adaptively; at n=1 it is known without a probe. In particular at six names the trusted parity gives three fresh primes with feedback but four fixed, and at fourteen it gives four with feedback but five fixed. This is a different restriction from even-only probes with **unconstrained** native flags, whose saturation sizes concern ordinary Hamming spheres.

## Reduction and adaptive budget

If the native answer y is even, it is correct: flipping exactly one native bit would make it odd. If y is odd, exactly one native flag is wrong, so the n possible corrections are the coordinate vectors and every future answer is truthful. A parity query, after subtracting its predicted response on y, tests whether the erroneous coordinate is in the mask. The allowed masks have even cardinality.

At the first step with n≥3, take a mask consisting of 2^(e−1) coordinates. It is even, nonempty and proper; both answer branches have at most 2^(e−1) candidates. Thereafter any binary split of the candidates can be implemented: pad it by a coordinate already excluded whenever the mask would have odd size. Binary search finishes in e probes. The lower bound is n candidates in a binary decision tree. At n=2 each even mask contains both coordinates or neither, so even the first split is impossible.

## Fixed labels and the exact zero-sum hole

For a fixed bank, attach to each native position i the binary string formed by its coefficient in each auxiliary query. These n labels must be distinct because the native-odd transcript leaves exactly one unknown error position. Every row is even iff the XOR of the n labels is zero. The entire question is therefore: which sizes occur for zero-sum subsets of F₂^e?

For e≥2 they are exactly all sizes from 0 to 2^e except 2 and 2^e−2 (which coincide at e=2). No two distinct labels sum to zero, and the full space has sum zero, so the complementary size is excluded. To construct the rest, partition into cosets of a two-plane; each full coset sums to zero. Multiples of four use full cosets. The classes 1 and 3 mod four use respectively the zero vector or the three nonzero vectors in the original two-plane, followed by untouched full cosets. For a size congruent to 2 mod four, the first nonexcluded size is six. When e≥4, in a four-plane U⊕V built from two independent two-planes, take (U\{0}) ∪ (V\{0}); its six labels sum to zero. Add cosets of U outside that four-plane up to size 2^e−10, then also take the complement of the six-label set for size 2^e−6. These cover the required sizes (for e≤3 there is no such required size). Complements and construction are over labels, not over adjacent prime residues.

Thus at e=ceil(log₂ n) only the one exceptional size n=2^e−2 with n≥3 fails. One extra bit makes it an allowed size, and the label columns give the required parity probes. A small subset-XOR dynamic program separately checked the classified sizes for e=2,3,4,5.

## Arithmetic instance and general absorption rule

Take two fixed primitive rational lines with bracket 3, require the carrier to be invertible modulo 3, and choose all possible ramified support primes congruent to 2 mod 3. The sign generator −1 and each support generator are then nonsquares mod 3. By the [marked-pair square-unit criterion](https://github.com/eliottcassidy2000/math/blob/47a5fe512632362c9e0b7162437e4bb3b88a2beb/research/heraclitus-witt-two-fixed-lines-squareclass-height.md), precisely the even native vectors are admissible. Restrict auxiliary primes to split in the quadratic field of the product of the native generators; its Legendre equation is exactly that the query mask has even cardinality. The original reciprocity/CRT construction supplies each even mask at fresh primes. No additional correctness information is charged to the geometry: it enters as the explicit two-line promise.

More generally, if trustworthy linear constraints Hz=b include a row combination h of **odd** Hamming weight, an even-only menu loses no information or checking power at all: replace any odd query r by r+h and adjust its answer by the known value h·z. This does not change which physical reports can be lies. So the interaction is not controlled solely by the number of trusted constraints; it matters whether their row space meets the odd coset. The example above deliberately uses a setting where there is no odd trusted combination. All statements concern recovery of the determinant mark, not reconstruction of the full frames.
