# Full ballot-order first-hit least representatives at comparable physical heights

2026-12-25. Strengthens the high-digit cooling-suffix subbank by using one growing letter and one fixed tail letter; no growing reserve is needed when both letters themselves are formal first-hit tapes.

Put α=log₂3, a=α−1, K_k=floor(αk), δ_k={αk}, f=α log₂α−(α−1)log₂(α−1). For every sufficiently large eligible k (0<δ_k<a) there are Θ(2^(fk)/k^(3/2)) distinct legal first-hit residues whose **least positive representatives** lie in [ε3^k,(1−ε)3^k], for ε=1/(4·3^7). These representatives are sufficiently high for the logarithmic-form first-hit equivalence. This is full ballot-order mass at comparable heights (not uniform distribution or arbitrary smaller height windows).

Proof: select r=4 when δ_k≤1/4 and r=6 otherwise, and put q=k−r−1. Both fixed r are eligible: δ₄=4α−6≈.33985, δ₆=6α−9≈.509775. For r=4 one has δ_q=δ_k+1−a−δ₄∈(.075,.326]; for r=6 one has δ_q=δ_k−(a+δ₆−1)∈(.155,.491). These lie strictly in (0,a). Both identities give δ_q+δ_r=1−a+δ_k, so K_q+K_r+2=K_k.

Choose a q-odd first-hit block from the full distinct ternary class bank, retaining a bounded normalized offset. There are Ω(2^(fq)/q^(3/2)) such blocks by the [all-eligible ladder law](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8) and the bounded-offset multiplicity argument. Fix one tape per class. Independently choose one of two distinct r-odd first-hit tapes:
```
r=4: EEOOOO, EOEOOO
r=6: EEEOOOOOO, EEOEOOOOO.
```
Their affine intercept numerators with denominator 3^r are respectively (65,73) and (665,697); the differences are units mod3, so the residues are distinct. (The full r=6 bank has seven tapes and seven distinct classes.) Concatenate the exact word E, block_q, block_r, O.

This has k odds and K_k steps. The real walk starts at height 1 after E; each block has positive proper partial sums relative to its start and then drops by its δ. After the first block the height is 1−δ_q>0; after both it is 1−δ_q−δ_r=a−δ_k>0. The final O is the first negative passage, with final loss δ_k. This works no matter how close δ_k is to a. Normalized affine offset is bounded independently of k (bounded q-letter offset, fixed r-letter offset, initial positive heights, final bounded term).

To see distinctness, the initial E is multiplication by 2, a unit mod3^q; distinct q-letter input classes therefore distinguish the low q digits of total input. Within any fixed q-letter fiber, the two r-letter choices distinguish the next r digits: substituting the q-block affine expression multiplies subsequent intercept changes by 3^q and a unit; later final O affects only the last additional modulus digit. Hence each fiber has two distinct classes modulo 3^k whose difference is a nonzero multiple of 3^q. Their least representatives on the circle of circumference 3^k are separated by at least 3^q. The union of the two boundary intervals [0,ε3^k) and ((1−ε)3^k,3^k) has circular length 2ε3^k<3^q, because k−q=r+1≤7. At most one of the pair is in this union. Keep the other; this supplies at least one interior least representative per q-letter fiber. Since k−q∈{5,7} is fixed, the full Ω(2^(fk)/k^(3/2)) order survives. The matching upper bound is the total first-hit tape count.

The first-hit formal words are actual first smaller positive inverse endpoints at their integral representatives for sufficiently large k: [record/physical affine argument](https://github.com/eliottcassidy2000/each-problem/commit/ddb4052699ee6705b272018e80026cdf4e1ceaa5) bounds normalized offset by O(k) and linear forms in two logarithms price every proper positive slope margin by an inverse power of k, so height ε3^k dominates both. This says a smaller inverse ancestor exists for those selected starts at that depth; it is not a forward descent theorem for the original Collatz conjecture.

## Comparison with the earlier fixed-letter subbank

Repeating many modest cooling letters gives a Frostman bound at many nested scales but loses exponential or polynomial count factors. The present two-letter construction only guarantees macroscopic interior mass, using one large full-entropy letter and a fixed two-choice highest-digit salt. It does not establish that a full-order subset is equidistributed across a growing number of physical intervals.

Archive dictionary: [first-exit register](https://github.com/eliottcassidy2000/abstract-structures/blob/d1745f2f7a4965ee6da9c1ba3fa7d805d4380ab5/abstract-concepts/first-exit-first-return-shared-contact-register.md), [adaptive inverse valuation sheet](https://github.com/eliottcassidy2000/math/commit/6b6ae108738086be8e4d43923a7a5728bc42585d), and [singular count observer](https://github.com/eliottcassidy2000/math/commit/03f20b10bf3c44725269e35c450589577d20d438): first-hit address, physical least positive representative, and count-observer fractal are three different objects.
