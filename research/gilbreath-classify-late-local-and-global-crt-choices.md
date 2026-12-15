# Which late CRT reflections cost extra coordinates?

The [local-sign example](https://github.com/eliottcassidy2000/math/blob/58530a09bdf830dd2f32642fe687773e1e84b196/research/gilbreath-width45-late-local-signs-free.md) gives two free late pairs at the 45-coordinate wheel cut. Here is the complete classification for independently selectable local reflections, with and without an additional independently selectable global reflection. Both choices are made after all six prime reads. The underlying tensor and integral conventions are those of the [primitive contrast](https://github.com/eliottcassidy2000/math/blob/40d1a8391ab4f5e8f0d90ce1fee6e8d9b06a5b23/research/gilbreath-rank45-primitive-contrast-and-centering-smith.md).

- **Exactly three maximal free pairs:** {5,13}, {5,17}, {7,11}. Prime 3 is optional and free in every case: it has a one-dimensional odd contrast, so reflecting there just negates the tensor. No set of three effective primes is free.
- **Global reflection with extras:** width 55 remains possible precisely when the independent local extras are a subset of {5,11}, again with prime 3 optional. Adding a global switch to either of the free pairs {7,11} or {5,17} costs 90, not 55 or 45.
- **All independent reflections** cost exactly 120. This is an integer factorization width, not a bound on the torsion of a direct unsaturated stacked matrix. Nor is it a claim about actual prime gaps or storage in bits.

## Proof and exact finite certificate

At prefix S, the column span of the tensor for output reflection g is the reflection of the baseline column span by g restricted to S. Reflections on unread axes simply multiply by an invertible matrix on the right. Thus the sum of spans is stable under the prefix reflection group. Over Q, grouping using its characters gives the direct sum of the column spans of the corresponding row blocks. In an odd finite field the same block computation gives a rational-rank lower bound; the sum over blocks of min(row count, column count) is a rational upper bound.

For an explicit basis on the nonzero residues mod p, write n=(p−1)/2. Use even vectors e_i+e_(p−i)−e_1−e_(p−1), 2≤i≤n, and odd vectors e_i−e_(p−i), 1≤i≤n. Evaluate the arc indicator on the tensor product of these vectors directly, so there is no division by an averaging denominator. Flatten on each prefix subset. For local extras L a row block is indexed by the set of odd factors intersected with L. If a global reflection is also allowed, further index by the parity of the full set of odd prefix factors. This realizes the character block formula including trivial projected characters.

Use the dynamic recurrence
```
D(∅)=1;
D(S)=min_(p∈S) max(D(S minus p), rank_of_shared_read_at(S)).
```
Apply it once with ranks modulo 65521 and again with the block dimension upper bounds. All 64 final lower/upper pairs agree (32 effectively different local sets for each protocol). The computed tables below use subset-mask bits in order (5,7,11,13,17), least significant first:
```
local only:
45,45,45,55,45,55,45,55,45,45,55,66,55,55,90,99,45,45,75,90,55,55,90,99,66,66,99,99,108,108,120,120
local plus global:
55,55,90,99,55,55,90,99,66,66,99,99,108,108,120,120,90,90,99,99,108,108,120,120,120,120,120,120,120,120,120,120
```
For replay: initialize the value on CRT unit u to 1 if (u−5141 mod 255255)≥127627, otherwise 0. For each of the six axes, replace entries by the sums with signs in the displayed basis vectors, in order all even then all odd. For every S, reshape rows on S and columns on its complement; split rows by the displayed block key, count the blocks' nominal sizes and perform ordinary modular elimination within each block. For the full set S use a single suffix column. There are 970 distinct (prefix, effective local sign set, global flag) rank/bracket calculations, with duplicate projections reused. At the integer level, choose bases in the saturated prefix-span lattices; since each rational span at a later cut is included in the previous span tensored with the next free axis, all bond transfers are integral.

The [late global sign width 55](https://github.com/eliottcassidy2000/math/blob/c47c7d62ffbdb13bebe0ca55d7b6f9037256788c/research/gilbreath-wheel-integral-width45-and-late-shared-sign55.md) and the [common-sign deadline](https://github.com/eliottcassidy2000/math/blob/26d9f106b3a4c1cf5240417e9f66030893e19ac3/research/ramanujan_gilbreath_common_sign_read_deadline.md) fix different quantifiers. Here it is the support of additional independently selectable local reflections that changes. As in the [signed wedge CRT order obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/68a4875b97a216fb37a12f648b9f8b875235d28b/abstract-concepts/signed-wedge-crt-order-obstruction/README.md), the common mark is not the product of independent local decisions. The [Petersen signed-character comparison](https://github.com/eliottcassidy2000/math/blob/09b088b3b6203475972a13b04b4a0bfdc5f3d077/research/petersen45-two-reflection-sector-classification.md) gives a concrete reason not to equate matching totals with matching reflection carriers. The width calculation keeps possible readouts; it never forces local square conditions to have a common sign.
