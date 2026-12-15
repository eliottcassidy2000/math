# Any Fermat factor becomes an exact binary clock in the volume

Let m_n=2^(2^(n−1)), V_n=4m_n(m_n+1)(m_n−1)^2, the positive half-edge determinant. Fix any prime p dividing F_k=2^(2^k)+1, with e=v_p(F_k), and restrict to n≥k+2. This is the stable (0,e,e) Smith state in the [witness-prime ladder](https://github.com/eliottcassidy2000/math/blob/17999fadb9df3e6a0dcc813ad17a32747a0cd03d/research/berggren-fermat-witness-prime-smith-three-state-ladder.md). The valuation is constant, but the digits are not.

**One volume:** the first nonzero digit of V_n determines n mod 2^k. No finite precision at this place uniformly separates the two lifts mod 2^(k+1). More precisely their p-adic closures give exactly the same volume ball, with uniform Haar distribution within each.

**Two consecutive volumes:** put W_n=V_n/p^(2e). The first digit of W_n and the first nonzero-order digit of W_(n+1)−4W_n determine n mod 2^(k+1). The latter difference needs normalized precision p^(e+1) unless p=5, where it needs 5³. This depth is sharp even given exact W_n.

## One volume

Let B=2^(2^(k+1)) and a=2^(n−k−2), so m=B^a. We have v_p(B−1)=e because B−1=(F_k−2)F_k. Set c=(B−1)/p^e, u=(m−1)/p^e. Hence u≡ca mod p, and W≡8c²a² mod p. Since 2 has order exactly 2^(k+1) mod p, the power 4 has order 2^k: these are precisely 2^k different first digits.

For the sharper ambiguity, fix an index residue mod 2^(k+1). Along that class a runs densely and uniformly through a coset a₀(1+p^e Z_p) by the lifting law for B (successive powers of a unit with v_p(B−1)=e run once through each quotient of 1+p^e Z_p). The map a→u is an isometry: the valuation of (B^a−B^b)/p^e equals v_p(a−b). Also u≡ca mod p^e by the binomial theorem. Finally u→W=4(1+p^eu)(2+p^eu)u² is an isometry on each unit residue class mod p, by its unit derivative and reduction 8u². The volume image of each index phase is therefore a full ball mod p^e. Shifting the phase by 2^k multiplies a₀ by 2^(2^k)≡−1 mod p^e; since W≡8u² mod p^e, both phases give the same ball. Thus all finite precisions leave the two phase possibilities; the statement about exact W concerns limiting parent charts, not different positive integers giving identical infinite p-adic expansions.

## Two consecutive volumes

For x=m−1 the exact ratio W_(n+1)/W_n=m(m²+1)(m+1) expands as
```
4 + 10x + 10x² + 5x³ + x⁴.
```
For p≠5, subtract 4 and divide by p^e: the first digit is 10u mod p. For p=5, e=1 and the first digit after dividing by 25 is 2u mod 5. Multiply by the known unit W_n to apply the same formula to the difference instead of the ratio. The first surviving digit chooses the sign of u, giving a mod p, hence n mod 2^(k+1). Below this precision the second read is just 4W_n and supplies nothing even if the first volume is exact on its two compatible charts.

Direct finite replay of one full dyadic period at each witness 3,5,17,257,65537,641 gave respectively 1,2,4,8,16,32 single-read phases and 2,4,8,16,32,64 two-read phases. In particular 641, **a factor of composite F₅**, yields n mod 32 from one volume digit and n mod 64 from two reads: this effect is entirely insensitive to whether F_k is prime. It is not a Fermat-prime criterion.

Archive context: [same-place ternary lag law](https://github.com/eliottcassidy2000/math/blob/68cb36008f5da465a5d8ae81af1cb926384e2963/research/berggren-two-rung-volume-ternary-sharp-lag.md), [fifth-place repair of the ternary branch](https://github.com/eliottcassidy2000/math/blob/75304c00f75443e5393b83150ec5aa583e9822b5/research/berggren-fermat-spine-fifth-volume-decodes-ternary-orientation.md), and [the antipodal Petersen sheet-bit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/48975df0bd6c8fbb12a8528ee43e0c6eaac0d28b/abstract-concepts/tetrahedral-ports-petersen-and-sheet-bit.md). The first report is invariant under a swap of the two surviving phases, as in the antipodal model; the second marked report detects the swap. No global torsor construction follows.
