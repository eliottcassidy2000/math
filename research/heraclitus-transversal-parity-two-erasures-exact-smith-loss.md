# Any two erased transversal reports remove exactly the top two Smith factors

Take k≥2 disjoint parity blocks, the i-th with an **even** number u_i≥2 of free bits and one XOR parity site. Report every nonempty named transversal on these k blocks. By the [full-bank Smith calculation](https://github.com/eliottcassidy2000/math/blob/8a666241a69015e5ce8fd2da11bbd80605266be5/research/project-zeros-transversal-hypergraph-parity-smith-simplex.md), the largest factor is 2^D, D=2k−1, with multiplicity one; the next is 2^(D−1) with multiplicity Σu_i. I obtain the following complementary erasure law:
* Deleting **any one** named report removes precisely the unique 2^D factor.
* Deleting **any two distinct** named reports removes precisely that factor and **one** factor 2^(D−1). Every other invariant factor remains unchanged.

For three blocks of two free bits, the Smith list after any two erasures is 1^6, 2^15, 4^20, 8^15, 16^5. This is independent of whether the erased reports are top transversals, proper faces, or one of each. It is different from [keeping just the top faces](https://github.com/eliottcassidy2000/math/blob/5d333b42514a4f013e12e4a538f6d9e4a0087817/research/erdos-top-transversal-only-parity-smith-factors.md), or replacing the entire report bank with a different unnamed syndrome cover.

## The leading characters remember every erased address

Let G be the report-coordinate lattice modulo the integer span of the observations. Deleting a coordinate c quotients G by its unit vector [e_c]. Use the downward-closed integral transform from the full-bank proof: on a transversal A, the product column is isolated by inclusion–exclusion of the named subsets of A. At one block the high column is the parity site minus the sum of all free sites; its coefficient vector has entries all odd. For an omitted block its summed coefficient is 1−u_i, also odd. A free column selecting site j has coefficient one at that site, zero elsewhere, and summed coefficient one when its block is missing.

Applying this to the top product of all high columns defines a character χ₀:G→Z/2^D. In report coordinates it is odd on every unit [e_c]: to get the coefficient on c apply inclusion–exclusion, and then sum the omitted-block weights just described. The character table of the next layer consists of one free choice (i,j) with high columns in all other blocks. Its characters χ_(i,j) have target Z/2^(D−1). Modulo 2 their values on the report c are:
```
1 if c omits block i, or uses free site j in block i;
0 otherwise.
```
Indeed the omitted free factor sums to one, and every omitted high factor sums to an odd number. The sign from inclusion–exclusion does not affect these fingerprints. For a fixed block, the fingerprint is all ones for an omitted block, all zeros for its parity site, and a single one for a named free site. Since u_i≥2, these are distinct. Thus two different report addresses always differ on some χ_(i,j) modulo two.

## Quotient by the erased unit vectors

In an abelian 2-group with a largest summand of order 2^b, any element read with odd value by a character to Z/2^b generates a direct summand of that order. For instance, rescale the character so that it sends the element to one, and use it as the retraction. Quotienting removes just this cyclic factor. Apply this first to χ₀ and the first erased address c.

For another erased address d, reduce χ₀ to modulus 2^(D−1) and choose λ=χ_(i,j)(e_c)/χ₀(e_c) at that modulus. The character χ_(i,j)−λχ₀ now vanishes on e_c and descends to the first quotient. At e_d its value is odd, by the differing fingerprints and the fact that χ₀ is odd on both units. The first quotient's largest factors have order 2^(D−1), so quotienting by e_d removes exactly one such factor and no other. This completes the address-independent claim.

The calculation concerns a finite parity observer and independent named omissions; it supplies no arithmetic Frobenius transport.
