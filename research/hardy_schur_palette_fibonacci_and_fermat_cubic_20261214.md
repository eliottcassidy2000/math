# A Schur seed count is one ninth of a Fermat cubic

The [golden-ratio Schur rails](https://github.com/eliottcassidy2000/math/blob/49300b843722b0b0a94ff63690cf4147b8c8aab9/research/schur_golden_ratio_rails_and_exact_631_1609_towers_20261214.md) and the [cubic-palette criterion](https://github.com/eliottcassidy2000/math/blob/31702b517cd6b8fa4b9bee77235af2905940ef6d/research/hardy_cubic_characters_exact_schur_strata_and_511_20261214.md) meet over finite extensions. The number of normalized three-color seeds is **exactly one ninth of the point count on the Fermat elliptic cubic**. The classical cubic Jacobi-sum calculation underlying this identity appears in [Katre and Rajwade’s discussion of cyclotomic numbers](https://scispace.com/pdf/on-the-jacobsthal-sum-phi-9-a-and-the-related-sum-psi-9-a-3jmqt8bog5.pdf#page=4). Here we use it to construct actual additive relations between multiplicative orbit classes.

## The two counts are the same after normalization

Let q≡1 mod 3 be a prime power, χ a nontrivial cubic character on F_q, ω a primitive cube root of unity, and N the number of x with χ(x)=ω and χ(1+x)=ω². Write J=Σχ(y)χ(1−y), extending multiplicative characters by zero at zero. The substitution y=−x works because χ(−1)=1. The two indicator factors give nine Jacobi terms. The both-trivial term is q−2; the four one-trivial terms contribute 2 in total, and the two inverse-character terms contribute 1 in total. The two matching-character terms are J+conj(J). Thus
```
9N = q+1+J+conj(J).
```

For E: X³+Y³=Z³, count the affine solutions by summing (1+χ(y)+χ²(y))(1+χ(1−y)+χ²(1−y)). Here each 1 is the constant function, also at zero. The affine count is q−2+J+conj(J). Add the three points at infinity to get **#E(F_q)=9N**. In particular N>0 without appealing to an asymptotic: E already has the points at infinity. The bound |J|=√q also gives N≥(√q−1)²/9.

This gives a precise appearance of 27 in the seed count. In Z[ω], J≡−1 mod 3: modulo (ω−1)² expand χ(y)χ(1−y) to first order; the sum of its exponents is zero mod 3 because the product of y(1−y) over y≠0,1 is 1. Thus if J=A+Bω, then B is divisible by 3. With L=2A−B=9N−q−1, the norm identity gives
```
4q = L² + 27(B/3)².
```
The 27 is from the Eisenstein norm and the cubic-character congruence; it does not identify a tournament on 27 vertices.

## Perfect orbit packings over extensions

For any subgroup H of F_q^×, a perfect packing of F_q^×/H into Schur triples exists iff 3 divides its index. Necessity is counting. For sufficiency choose a cubic χ on the quotient and one x counted above. Translate (1,x,1+x) by each kernel class; it covers the three fibers exactly. There is no odd-order requirement for this finite-field statement.

For H=⟨2⟩ and odd p, put h=ord_p(2); the orbit count in F_(p^n) is (p^n−1)/h. The *least* extension degree with a perfect packing is:
- 1 when 3 divides (p−1)/h;
- 2 when p≡2 mod 3;
- 3 when p≡1 mod 3 and 3 does not divide (p−1)/h;
- none when p=3.

Indeed for p≡1 mod 3 the change in the index's 3-adic valuation is exactly v_3(n), using the geometric sum. At p=7 the first three counts are 2,16,114; the cubic extension packs all 114 using 38 triples, with 36 choices of normalized seed for a fixed cubic character. The field F_343 does not contain a root of x²=x+1: the polynomial is irreducible at 7, and a root would force the dimension to be even.

## The projective Fibonacci rail

When x²−x−1 is irreducible at p, write α for its root in F_(p²). The class of α in F_(p²)^×/F_p^× has order equal to the first positive n with p|F_n, since α^n=F_n α+F_(n−1). This is the Fibonacci rank of apparition in a projective address, as distinct from the [old torsion-and-iteration reading of ranks](https://github.com/eliottcassidy2000/math/blob/6246d1f7946b062978a75bea7e6da32f6744e9c5/05-knowledge/results/collatz_lucas_monotile_discrepancy_20260930.md). If the projective order is divisible by 3, then consecutive projective triples along α-cycles all carry actual Schur relations α^j+α^(j+1)=α^(j+2). Multiply each triple by one representative of each class of F_p^×/⟨2⟩ to fill three projective fibers.

At p=23, the Fibonacci rank is 24=p+1 and the quadratic field packs all 48 doubling orbits into 16 triples by this rail. The same field has 64 normalized cubic seeds, corresponding to 576 elliptic points. These are two different constructions with the same packing goal, not the same partition.

[Replay](check_hardy_schur_finite_field_palettes_20261214.js) checks both extension examples, cardinality obstructions, and the small-field controls. None of these extension-field matching results asserts a short-hop theorem for the cyclic ring Z/p^n or resolves an Erdős problem.
