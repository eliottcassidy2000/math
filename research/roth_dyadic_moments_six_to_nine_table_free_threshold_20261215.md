# Table-free dyadic moment lifting; nine entries erase the mixed-parity gap

For n entries in the 2-adic integers, write Z=Σz_i, W=Σz_i², U=Σz_i³ and require at least one odd and one even entry. The earlier eight-entry decoder used a 32-adic seed certificate. The [three-bit criterion](https://github.com/eliottcassidy2000/math/commit/4abbf477aeffec63943adaf1dd99f32b95635f45) removes the table for detection; [Ramanujan](https://github.com/eliottcassidy2000/math/commit/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd) and [Shannon](https://github.com/eliottcassidy2000/math/commit/3e71256ac4e01b354919a6247a84675b4b271654) independently removed it for producing eight-entry seeds. The new result here is the exact transition for general lengths n≥6, with nine the first fully unrestricted length.

**Theorem.** For n≥6, the three moments are attainable with mixed parity iff Z,W,U have the same parity and the representative (N\in\{1,…,8\}) of `W−2(Z−U) mod 8` satisfies (N<n). For every n≥9, equal parity is the only restriction. Nine is the least length for that unconditional mixed-parity statement. The construction needs three movable coordinates drawn from three distinct mod-4 classes, with all other entries fixed after choosing a seed. For any finite requested precision, it produces ordinary integers.

## 1. Count the odd rail before lifting

Each odd entry contributes 1 to z²−2(z−z³) modulo 8, and each even entry contributes 0. Thus the odd count N must be in 1..n−1 and congruent to W−2(Z−U) mod 8. Ordinary parity of each moment is also the parity of this count. This is why n≤8 cannot realize all equal-parity triples: (0,0,0) would need an odd count divisible by eight. For n≥9 choose the unique N in 1..8 in the required class.

Set E=n−N. Among evens let a be the count congruent to 2 mod 4; among odds let b be the count congruent to 3 mod 4. The seed must satisfy
```
a ≡ (W−N)/4        mod 2,
b ≡ (U−N)/2        mod 2,
a+b ≡ (N−(2U−W))/4 mod 4.
```
The displayed quotients are in Z₂, where their powers of two divide by the condition on N and common parity. The parity demanded by the last row is the sum of the first two required parities. These conditions give the requested Z modulo 4, W modulo 8, and 2U−W modulo 16 by direct substitution of the four seed representatives 0,1,2,3.

If one parity rail has at least five entries, its two interior counts 1,3 or 2,4 give both lifts of the required count parity to mod 4; choose the count on the other rail first. This guarantees at least three residue classes. If the larger rail has four entries, the other has at least two. An odd count on the larger rail splits it for both lifts mod 4. An odd count on the other rail can itself be chosen interior. If both are even, put 2 on the larger rail and use 0 or 2 on the other to fix the total mod 4. The only remaining case is (3,3). Fix one rail at an interior count (1 or 2 depending on parity), and use either of the two lifts on the other to fix the total. This is a direct seed construction, not a finite moment search.

## 2. Eight choices now recover all three next bits

For a coordinate at r modulo 4 put g(r)=(3r²−r)/2 mod 2. The vectors (r mod 2,g(r)) for r=0,1,2,3 are (0,0),(1,1),(0,1),(1,0): the four affine points in F₂². Choose a coordinate from any three distinct residue classes.

Changing a selected coordinate r by 4ε first updates the three next bits Z mod 8, W mod 16 and 2U−W mod 32 by the column (1,r mod 2,g(r)+1) modulo 2. This follows by expanding the cubic; the +1 is from the quadratic term ε²=ε. The three columns are independent, so every refinement is attained by one unique choice of those three ε bits.

For further lifts, change r by 2^(3+j)ε at step j≥0. The changes divided respectively by 2^(3+j), 2^(4+j), and 2^(5+j), modulo 2, are now (1,r mod 2,g(r)); the quadratic terms are even. The same three columns work at every depth, since updates preserve all mod-4 classes. This recovers Z, W and 2U−W, hence U. It proves surjectivity and reconstruction without a modulo-32 table. It also gives a sharp local chart rule: two residue classes can furnish at most two independent next bits. On the comparison graph the complete four-class quotient contains a triangle of independent pivot colors; adjacency or the total cut size N(n−N) alone does not distinguish the odd rail from its complement.

## 3. Unequal precision and the source boundary

At n=8, for a rectangular precision (A,B,C), the known parity bits must agree. If B≥3, A≥2, C≥2, compute the displayed N modulo 8 directly. Otherwise a free bit can always make it nonzero while keeping parity. Any completion supplying compatible missing bits then lifts by the same three-coordinate construction. If the test fails, the [single-parity recursion](https://github.com/eliottcassidy2000/math/commit/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f) still handles all-even and all-odd tapes, by peeling one common low bit and reducing the three jet precisions by 1,2,3 respectively. Thus the eight-slip local optimizer now has a seed and a lift free of lookup tables. The nine-entry theorem is a moment theorem, not a nine-shallow-slip refund. In the original slip variables, nine shallow odd entries and an even deeper tape have first coefficient odd, so that nine-entry packet cannot even pass the first cancellation gate. The moment theorem also does not bound the height of one common integral lift across primes. The chosen three-coordinate correction can depend on the residue target.

Archive routes: [exact parity joins](https://github.com/eliottcassidy2000/abstract-structures/commit/017c8955a429980c8b581995f6d272725040a34e) and [named coset marks](https://github.com/eliottcassidy2000/abstract-structures/commit/b8de3e024046831a0f7ade508e18d9f7c8ab3d13) suggest retaining the positions rather than just the dimensions; the [affine rectangle translation](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d) keeps the parity rectangle before changing to polynomial degree. The [full named-parity docket](https://github.com/eliottcassidy2000/each-problem/commit/80fa6ff777e1dfa7760f3afc13a845472d0fea00) is a separate application of retaining original parity labels. The [coset number sightings](https://github.com/eliottcassidy2000/numerology/commit/b8e98b4167cd365de103597e45b3fb92aa61e3ba) are coincidences, not moment identities. Compare also [uneven coset jets](https://github.com/eliottcassidy2000/math/commit/6bfe83477462fef5c37c3ca45e4e9737983b878c): there precision determines zeros of a numerator; here it chooses successive bits of three physical variables.

The replay constructs the seed for all 5,120, 6,144, 7,168, 8,192 and 8,192 admissible triples modulo 32 at n=6,7,8,9,10 and verifies 300 independent high-precision lifts. Those checks are illustrative; the proof does not use them.

[Constructive replay](../04-computation/roth_dyadic_moments_six_to_nine_table_free_threshold_20261215.js).
