# The forbidden fifth traversal still has unbounded admissible prefixes

[Euler's mod-five obstruction](https://github.com/eliottcassidy2000/math/blob/6aadd901ea83922d3cafb4779658c39dbd20527b/research/euler-gilbreath-fifth-traversal-impossible-mod-five.md) excludes a full fifth same-turn arm. It does not give a bounded excess over the four-arm depth. In fact the [four-arm Pell chart](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md) has all-prime-admissible fifth prefixes of arbitrarily large length, with length Ω(log log H) along an explicit sequence of caps. No actual prime adjacency is asserted.

## Save a room of holes, not just the last hole

Fix an integer B≥1600. Use the negative Pell equation u²−2J²=−1, and choose J≡1 modulo the product of all odd primes at most B, as in the four-arm chart. Set H=J+1 and append the first K=⌊B/32⌋−2 gaps 2,3,…,K+1 of the fifth arm, where J>K+1. The four existing signed discriminants are
```
z, C−z, z−E, C+E−z,    C=8J²+2, E=8(J²−1).
```
At p≤B one has E=0. The fifth discriminant is z−2E=z, an already-present test. The same small-prime choice as in the Pell chart avoids the two triangular images and the initial point, so this whole fifth prefix adds no new obstruction at these primes.

At p>B the Pell identities exclude inconsistent opposite-sign collisions in the **first four** discriminants. Collapse the harmless duplicates before counting. If r≤4 distinct roots remain, expand the r factors (1−χ) and use the [multiplicative Weil estimate](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9) for every nonempty subproduct. Each subproduct has simple roots; summing the degree-minus-one bounds costs at most 17√p. Removing the excluded roots costs at most 32 in the unnormalized sum. The four-arm miss count before the initial point is therefore at least
```
(p−17√p−32)/16 ≥ p/32   (p≥1600).
```
The initial point fills at most one of those holes and the fifth prefix at most K. Since p>B and K+1<B/32, there is still a good marked residue. This argument deliberately does **not** ask for a nonsquare fifth discriminant at a problematic prime: a fifth prefix visits only K positions, not its saturated image. The exact obstruction for the full fifth arm does not contradict the calculation.

All consecutive gaps within the appended ramp differ by one, including its junction with the preceding last gap 1. As in the four-arm example, row two is a single H−2 at the left followed by zeroes. Hence this admissible word keeps height H−2 to depth
```
4H−7 + ⌊B/32⌋−2.
```

## An explicit rate in the cap

Write (u+J√2)=(1+√2)(3+2√2)^T. For each odd p≤B the multiplier is a norm-one unit. If 2 is a square mod p its order divides p−1 in the split algebra; otherwise its order divides p+1 in the quadratic extension. Take T to be the least common multiple of these local orders. This gives the desired J≡1 at once. We have log T≤∑_(p≤B) log(p+1)=O(B) by the elementary Chebyshev bound. Also log H=O(T), so log log H=O(B). Conversely J>1 and J≡1 modulo the full wheel imply J is at least the wheel modulus plus 1; this is larger than K+1 for all sufficiently large B (for example by Bertrand's postulate). These choices give unbounded caps and K=Ω(log log H) on them.

Archive transfers: [the four-arm Pell chart](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md) provides compatible old collisions; [the exceptional prime obstruction](https://github.com/eliottcassidy2000/math/blob/9104a0e9802630dcae64b2c593f961a7f42c98d9/research/gauss-gilbreath-fifth-traversal-prime-obstruction.md) shows why taking the full fifth image is invalid for a prefix; the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the actual number of consumed sites instead of replacing them by an entire residue image.
