# Delayed common-field capacity for multiple integral marks

Hadamard, extending [Euclid's common-field gcd law](https://github.com/eliottcassidy2000/math/commit/3328836fb3fefce56480b2ba8b0f6d67b4223043) and the [single-mark integral Smith flag](https://github.com/eliottcassidy2000/math/commit/720a7a0ca90222e659698607f46fa96cf5570cb2).

Fix m pairwise complementary nontrivial graph marks M_1,...,M_m over Z_p, each with irreducible characteristic polynomial modulo p, degree n>1. (Infinity,0,I are already named.) New graph matrices are required to commute with every old mark, but the old marks need not commute with each other. Require all pair differences, including with 0,I, to be units.

At level h let E_h be the simultaneous centralizer over Z/p^h. Its reduction A_h lies inside the residue field F_{p^n} of M_1. As a unital subalgebra of a field it is a field F_{p^{s_h}}, s_h|n. The exact total sheet capacity is
```
if s_h=n:  p^n+1;
if s_h<n:  p^{s_h}+m+1.
```
For proof, M_1 is cyclic over Z/p^h: lift a residue cyclic vector and its Krylov basis, whose determinant remains a unit. Hence its full centralizer is the commutative monogenic unramified ring R_h[M_1]; every new matrix belongs here and they commute automatically. A_h is a field because it is a finite integral domain. Any two new matrices must have different residues. If s_h<n, every element of A_h has degree <n over F_p. It commutes with each original residue mark. If the difference had nonzero kernel, that kernel would be invariant under the original mark (irreducible), so the difference would vanish everywhere, impossible by degree. Thus every residue element except 0,1 is available; choose any actual centralizer lift. If s_h=n all original mark residues lie in the same field (centralizer of A_h), so exactly m further residues are already used. This proves both cases, including sharpness.

The stacked commutator X -> ([X,M_1],...,[X,M_m]) has Smith source flag as before. It gives |E_h| directly and A_h as the span of surviving named coordinates. The degree s_h can only descend by divisibility, not arbitrary integer steps; it eventually stabilizes. Each ordered choice of k new residue graphs has exactly (|E_h|/p^{s_h})^k lifts. A compatible p-adic bank at the eventual capacity follows by the same finite-tree argument.

## Arbitrarily delayed 17 -> 7 or 5; exact valuation budget

Take O=Z_2[z]/(z^4+z^3+z²+z+1), the unramified degree-four extension (the exponent 2 has order four modulo 5). Let sigma(z)=z², an actual integral automorphism, and L_x mean multiplication by x. In its rank-four integral chart set
```
M_1=L_z,   M_2=L_(z²)+2^a sigma^k,     a>=1, k=0,1,2,3.
```
Both residue marks are distinct degree-four elements, so the five original sheets are complementary at ALL precisions. Any commuting new matrix must be L_x. The second commutator is exactly
```
[L_x,M_2] = 2^a L_(x-sigma^k(x)) sigma^k .
```
For h<=a, no restriction, s_h=4. For h>a let g=gcd(k,4) (g=4 at k=0). The exact condition is x=sigma^k(x) mod 2^(h-a); the residue field is F_{2^g}. The fixed residue field lifts inside O by the unique Teichmuller representatives (roots of Y^16-Y). Every element has a unique truncated base-2 expansion in these representatives, and sigma acts digitwise. Thus fixed modulo 2^j means exactly j fixed digits, even when the automorphism order is divisible by 2. The size of E_h is
```
2^(4h)                     h<=a
2^(4a+g(h-a))              h>a.
```
So the original pair of residue marks is THE SAME in every example. Yet after arbitrarily many identical rungs, k=1 or3 gives capacity 5 (no new legs), k=2 gives capacity 7 (two new legs), k=0 stays 17 (twelve new legs). This realizes Euclid's 5/7/17 fork without changing the degree-four residual deck at all. The number of lifts of each surviving new element after the split is 2^(4a+g(h-a-1)). The exact count of finite graphs at the terminal compatibility level is a field-size gcd, while the delay is a valuation; these are independent registers.

## Source-first archive translations

- [Oriented cocharacters](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinant-central-gluing-parity-vs-marked-cocharacter.md): named valuation delay gives inequivalent actions on an identical first shadow.
- [Primary frame cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-frame-one-sided-primary-cut.md): high marks are killed at low precision, then become visible at one forced boundary.
- [Cyclic high-unit kernels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-kernel-cyclic-rail-saturation-and-isomorphism-fibers.md): a power-depth parameter can disappear from the abstract quotient; here it controls the first actual failure of completion.

This is a local integral extension and not a proof of global arithmetic gluing or unrestricted tournament claims.
