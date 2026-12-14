# All extension-trace aliases and compressed one-wheel decoders

2026-12-14. The [fixed fifth-extension decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/bd0b034695d77cf2794d266737779e35a7af9abb/abstract-concepts/gilbreath-quintic-fixed-fifth-field-decoder.md) and [cubic Eisenstein class](https://github.com/eliottcassidy2000/abstract-structures/blob/7d769fa4852875a306ed6a6c8e7ebf617d9996b2/abstract-concepts/bring-wheel-cubic-trace-eisenstein-alias.md) motivate two distinct questions: which traces really coincide after extension, and which different extension traces can be obscured by the wheel's parity correction?

Let p>5 be prime, and D_n(a,p)=α^n+β^n for roots of X²−aX+p. The Bring 3-torsion candidate set consists of |a|≤2√p with a≡p+1 mod 3. The following classifies **all** nontrivial aliases in D_n on that set:
```
p ≡ 1 (mod 3):  one Eisenstein triple when 3 | n, none otherwise.
p ≡ 2 (mod 3):  sign pairs {a,−a} for even n, none for odd n.
```
The first row's triple is exactly the degree-three class, regardless of any other factors of n. This is a candidate classification, not a claim that a single elliptic curve realizes several traces at the same prime.

## Why two different quadratic fields cannot collide

When D_n(a,p)=D_n(b,p), the unordered multisets of n-th powers of the two pairs of roots coincide: their sums agree, and each product is p^n. After choosing matching roots α,γ, their ratio is an n-th root of unity. Consequently their valuations agree at *every* place above p of the compositum. If a=0, both roots have valuation 1/2, whereas for b≠0 the roots have valuations 0 and 1: reduction modulo p has the distinct roots 0 and b, since |b|<p. So a zero trace can collide only with itself.

For nonzero a,b both imaginary quadratic root fields split at p, by those two simple roots. If the fields were distinct, p would split completely in their biquadratic compositum. The two valuations are independent across the four primes: in particular one can choose the extension prime on which α is a unit and γ is not. This contradicts equality of valuations. Thus the two roots are in the **same** quadratic field. No roots of unity of conductor 8 or 12 from a compositum can produce an alias.

## Sign, Gaussian, and Eisenstein rotations

In an imaginary quadratic field the roots of unity are ±1, except for the Gaussian and Eisenstein fields.

* A sign can occur only at even degree. On candidates it pairs a and −a just when p≡2 mod 3 (discard the trivial pair a=0).
* For Gaussian rotations write α=u+iv with integral u,v and u²+v²=p. The orbit traces are ±2u,±2v. At p≡2 mod 3 both u,v are nonzero mod 3, so none is a candidate. At p≡1 mod 3 exactly one of u,v is divisible by 3, and exactly one of the four traces has the required residue 2. Thus these rotations add no aliases on the candidate set.
* For Eisenstein rotations the prime must split, so p≡1 mod 3. The six unit rotations of a generator of either split prime give the same six traces after conjugation. Multiplying by a cube root preserves the trace mod 3 (reduction at the ramified prime above 3 sends that root to 1), whereas changing sign swaps the nonzero trace residues. The three candidates therefore lie in the one cubic alias from the [Eisenstein norm calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/7d769fa4852875a306ed6a6c8e7ebf617d9996b2/abstract-concepts/bring-wheel-cubic-trace-eisenstein-alias.md); they collide exactly when 3 divides n. No two of the unit-rotated roots here are conjugate, because at the two primes above p their valuations are different.

## A family of compressed single-wheel decoders

For **every odd multiple n of 5 with 3 not dividing n**, the wheel correction can be decoded modulo 25, and the exact unmarked F_(p^n) wheel count determines a for every p>5. No torsion congruence is needed for this upper bound. Use the same corrected wheel integer as in the fifth decoder:
```
U_n = 30 W(p^n)−11 p^n+4+24[p^n≡1 mod 5]
    = D_n(a,p)+15[D_n(a,p) even].
```
Modulo 5, D_n(x,p) is a permutation. Indeed for s with ns≡1 mod 24, Dickson composition D_s(D_n(x,p),p^n)=D_(ns)(x,p) gives the inverse. The two roots of X²−xX+p lie in F_25 and are nonzero, so raising to ns acts on them as the identity. The composition identity follows immediately by powering the two roots (for the classical Dickson setting see [Chou–Gomez-Calderon–Mullen](https://www.sciencedirect.com/science/article/pii/0022314X88900066)). Thus U_n mod 5 determines a mod 5. Because n is a multiple of 5, D_n factors through D_5(x,p); the latter is constant mod 25 on classes mod 5 since its derivative is divisible by 5. This distinguishes the correction 0 versus 15. Finally D_n is injective on the full Hasse interval for odd n with 3 not dividing n: the same-field argument above leaves no compatible nontrivial roots of unity.

One does not even need the full extension count for large p. For p>n², **the residue of U_n modulo 25 p^((n+1)/2)** suffices. Remove the correction as above, then compare candidate D_n values modulo p^((n+1)/2). For two distinct candidates a,b, p cannot divide a−b since |a−b|≤4√p<p. The divided difference is an integer. On the Hasse interval write D_n(x,p)=2p^(n/2) T_n(x/(2√p)) with the classical Chebyshev polynomial T_n. Its derivative is bounded by n²p^((n−1)/2), using |sin(nθ)|≤n|sin θ|. The integer divided difference is thus strictly smaller in magnitude than p^((n+1)/2). Divisibility by that modulus would force it to vanish, contradicting injectivity. For n=5 one may read U_5 just modulo 25p³ at p≥29, without enumerating or retaining an integer of scale p⁵. This is an information bound, not a fast algorithm to compute that residue.

If a full wheel read collides at any **other** odd degree coprime to 3, the traces must differ by exactly 15 as base candidates up to sign of their difference: the permutation property modulo 5 makes a−b divisible by 5, the torsion congruence makes it divisible by 3, and a−b divides the difference ±15 of the distinct extension-trace values. This narrows the possible failure to a divided difference of ±1 at separation 15; it does not classify the remaining degrees' hidden-bit collisions.

## Checks and archive cross-reads

Exact BigInt recurrence checks: 5,940 prime/degree banks for primes 7 through 997 and n=1,…,36, and 660 banks at n=5,25,35,55 for the one-wheel family (including the compressed residue when p>n²). The latter family was also checked on the full Hasse interval.

- [Mersenne phase fields and conductor layers](https://github.com/eliottcassidy2000/math/commit/6c0d18265a66b6f4f401f4bcb7020f460a950a62): local valuations distinguish strata that a global magnitude read might merge. Here valuations prohibit crossing into another root field.
- [Rounded tournament trace kernel](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/tournament-trace-determinant-quotient-kernel.md): distinguish a genuine equality of traces from a collision introduced by the chosen readout.
- [The mod-p² third-collision decoder](https://github.com/eliottcassidy2000/math/commit/28a42ad0aa71beb68dfb0d27e7bfdc60d597bf66) uses instead a residue ring and Hasse bounds after an additive branch stride. This result concerns finite extension fields and says nothing about the eventual RH sign tests or prime-gap occurrence.
