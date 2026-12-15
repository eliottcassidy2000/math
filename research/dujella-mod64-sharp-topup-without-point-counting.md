# The least modulus-64 Dujella repairs, by two marked halving ladders

Use the same Dujella curve, markings and equal-count bank B={53,59,73} as in [the graded calculation](https://github.com/eliottcassidy2000/math/blob/b1b9eb242604259fdbe4357f010639464f41d827/research/dujella-marked-place-bank-higher-power-lift-and-graded-repair.md). [Cauchy's modulus-32 result](https://github.com/eliottcassidy2000/math/blob/bfa653bc2a35a9bb5e3997f54c4e658f9fc67b3d/research/dujella-equal-count-bank-one-prime-mod32.md) finds 134177 by point counting. We can replace those counts by exact halving and reach the next layer.

**Results through modulus 64.** With the dyadic place 2 included in B, the least single additional good odd prime is **7,182,529**. Without the dyadic place, exactly **two** additional good odd primes are required. Among two-prime repairs, the smallest possible largest prime is **2,629,057**; at that largest prime, the least companion is **353**. Both displayed banks fail at modulus 128. These are finite certified least-prime statements about this marked frame.

## Why two ladders are the exact fast test

At depth k the new bit at a place has target 2^(k−1)G/2^kG for G=E(F_p). Hence a place can see two independent bits at layer k only if G contains full E[2^k], and in that case its graded map on every preceding layer has the same kernel on the available marked coordinates as the ordinary 2-descent map at p. Indeed on each of the two 2-primary cyclic factors of order ≥2^k, multiplication by 2^(j−1) is nonzero mod 2^j exactly for odd original coordinate, for every j≤k.

Test for full E[2^k] by starting with the two rational points (r1,0),(r2,0) and repeatedly taking one half of each. The lift pair is automatically a basis at each stage: doubling reduces any purported relation to one at the lower level, and the top-bit multiples of the new pair are the independent original 2-torsion points. If full torsion exists at the next level, *every* point of the chosen lower-level basis is divisible by two. Therefore no branching over choices is needed to decide full torsion.

Use the split [Bekker–Zarhin halving formula](https://arxiv.org/abs/1702.02255): choose s_i²=x−r_i with product −y, put u=s1s2+s1s3+s2s3, and take the half (x+u,−y−(s1+s2+s3)u). Tonelli–Shanks and direct doubling verify each step. Once a quadratic nonresidue is supplied, only polynomially many bit operations in log p per rung are needed. The deterministic replay finds a nonresidue by search, not by a claimed unconditional deterministic polylogarithmic theorem. Neither this exact full-torsion test nor the Legendre row test enumerates E(F_p). The Hasse filter only asks whether the interval contains any multiple of 2^(2k); the Weil pairing forces p≡1 mod 2^k. This separates the algorithmic model from point counting.

## Marked lower bounds and witness repairs

The old bank's higher blind spaces are represented by masks on (P1,P2,P3,T8,T2), low bit first. With place 2 included, the nontrivial spaces at k=3,4,5,6 are respectively
```
{0,15}, {0,7}, {0,2,5,7}, {0,2,5,7}.
```
Thus a single new prime must see all of 2,5,7,15 and have full E[64]. Up to the first successful 7,182,529, the p≡1 mod 64 sieve finds 15,239 good primes; 14,327 pass the Hasse interval filter, 2,704 also pass those marked Legendre tests, and precisely one of these has full E[64]. Its marked rows are (7,4); it has 7,184,384 points, of 2-valuation 13. In particular it cannot have full E[128]. At the next layer the unperturbed dyadic-inclusive bank still leaves dimension two, but this prime contributes at most one bit.

Without 2, at layer six all three free bits are blind in B. Two new odd primes can repair this only if one supplies rank two on these three bits. Replacing the dyadic mark filter above by that rank-two test, the least qualified prime is 2,629,057, with marked rows (1,4), leaving mask 2 (P2). It has 2,629,632 points, also of 2-valuation 13. Prime 353 has 384 points and sees mask 2 at layer six: directly, 32P2 is not in 64E(F353). Checking all smaller good primes proves it is the least partner with that larger prime. It sees the same mask at layer five (failure at five would imply failure at six by doubling); the large prime already sees the other old blind masks 5,7,15. Thus all layers through six inject. At layer seven the large prime supplies at most one bit and the 353 group supplies none (full rational two-torsion and v_2(384)=7 force exponent at most 64 on its 2-primary part).

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/f39cf92b02186afff1e4ed6e06696a4f9aa324d2/04-computation/dujella-two-halving-ladders-mod64.js) independently reproduces 134177 at depth five, both least large primes at depth six, and the companion 353. Only the final small companion search uses group enumeration. This optimizes a finite marked observation bank; it does not imply a least-prime bound at arbitrarily high precision or an integral height comparison.
