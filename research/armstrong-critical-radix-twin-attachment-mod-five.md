# A new mod-5 wall when a twin is attached to the Armstrong boundary

**Proved (fixed marked sector).** Start from the [critical-radix classification](https://github.com/eliottcassidy2000/math/blob/20f93b6f2648cad08eb1556519f9edb5d20e8df8/research/armstrong-critical-radix-fixed-shift-complete-classification.md) and [Riemann's joint carry test](https://github.com/eliottcassidy2000/math/blob/1f06095acc8d310234c5b5c5e7f440ef4a8f7bb7/research/riemann-armstrong-critical-radix-boundary-classification.md#several-shifted-entries). Let D be a nonempty finite set of distinct positive odd digits, L=lcm(D), c=2k²+1 and put
```
A=4(k²+1)², F=A−3, T=A−5, G_d=A+d² (d in D), L|c.
```
The lower marked prime is F; its forced adjacent-units companions G_d are at shifts d²+3. Attach a twin to F. The +2 orientation has no solutions for k≥1, because F+2=A−1 factors as (2k²+1)(2k²+3). For the −2 orientation the entire family F,T,G_d is admissible on at least one carry progression if and only if:
1. every prime of L is 1 or 3 modulo 8;
2. for every p|L and every d in D, d² is not −1 modulo p;
3. all d in D belong to the *same* one of the two sign-pairs ±1 and ±2 modulo 5.

In (3), no digit is 0 modulo 5 once (1) holds. These conditions in fact work on every carry progression. They are local feasibility only. If they fail, at most finitely many solutions are possible, since one value must equal the fixed blocking prime.

**Proof.** The carry has a solution exactly when −2 is a square at every odd p|L, with prime-power lifts by Hensel since k is a unit. Under the carry, A≡1 at such p, giving F≡−2, T≡−4 and G_d≡1+d². Away from the carry modulus, k runs freely modulo p. At 2 all forms are odd. At p≡3 mod 4, k=0 gives F=1, T=−1 and G_d=4+d²≠0. At p≡1 mod 4 with p>5, choose k²=−1: then F=−3, T=−5 and G_d=d²≠0. At 5 the class k²=4 makes T=0; k²=0 kills exactly the companion digit type ±1 and k²=1 kills exactly ±2. Neither of these last two classes kills F or T. Thus a joint wall exists exactly when both types occur. These residue choices are valid at every prime separately, the definition of admissibility, and CRT also combines any finite selection into one parameter class. The first new forbidden packet is D={1,3}: (n−2,n,n+4,n+12) cannot all be prime on this unequal-unit rail, although each companion separately passes every local test. For that particular packet and k≥1 all values exceed 5, so there are no exceptional solutions.

**Count and conditional converse.** The polynomials are pairwise distinct irreducible quartics over Q. In monic form each has x⁴+2x²+C with C=1/4,−1/4, or (d²+4)/4. A rational root would give a rational x²=−1±√(1−C), impossible. A factorization into quadratics either has zero linear coefficients (requires 1−C a rational square), or has equal constants v and opposite nonzero linear coefficients (requires v²=C and u²=2v−2). For C=1/4, v=±1/2 makes the latter impossible. For C=−1/4 or C=(d²+4)/4, C is not a rational square; d²+4 is strictly between d² and (d+1)² for d≥2, and d=1 is direct. Applying the [polynomial upper sieve](https://arxiv.org/abs/2211.11012) on the finitely many carry progressions gives O_D(X^(1/4)/(log X)^(|D|+2)) tuples with F≤X. Sieve dimension is exactly |D|+2: each irreducible polynomial contributes one root on average by Chebotarev and pairwise resultants are nonzero. Bateman–Horn predicts a positive constant at precisely that scale for every admissible D, not just a formal match to the twin constant. Arbitrarily large admissible packets exist: take distinct d=81^j for j≥0, so the only carry prime is 3, and every digit is 1 modulo 5. The +2 factorization and the mod-5 wall concern a marked quartic subfamily, not the unmarked Hardy–Littlewood triangle deficit.

## Numerology of the supplied fifteen counts

The first column is the *census index radix*, the second is the supplied count as a natural number, and the final column asks a separate question: in which radices is that value itself a **two-digit square-sum fixed point**? The two operations cannot be conflated. The table uses the supplied 203 convention.

| Census radix | Count | Factorization | Two-digit marks: radix and digits |
|---:|---:|:---|:---|
| 2 | 1 | 1 | none |
| 3 | 5 | 5 | 3: (1,2) |
| 4 | 11 | 11 | none |
| 5 | 17 | 17 | 13: (1,4) |
| 6 | 30 | 2·3·5 | none |
| 7 | 59 | 59 | none |
| 8 | 62 | 2·31 | none |
| 9 | 58 | 2·29 | 17: (3,7) |
| 10 | 88 | 2·2·2·11 | none |
| 11 | 134 | 2·67 | none |
| 12 | 87 | 3·29 | none |
| 13 | 201 | 3·67 | none |
| 14 | 103 | 103 | none |
| 15 | 203 | 7·29 | none |
| 16 | 293 | 293 | 138: (2,17) |

Only 5,17,58,293 appear in this precisely specified two-digit layer. The prime values 11,59,103 are excluded by the 3 mod 4 norm obstruction rather than by digit arithmetic. The entry 17 is G_1 at k=1: the packet (11,13,17) is an actual marked example, 13=(23)_5 and 17=(14)_13. This is why 17, but not 11, occupies a marked vertex even though both appear in the census. The two neighbors of 293 are 291=3·97 and 295=5·59, linking the 293 row directly to the count 59 without establishing a statistical correlation. The 29 factors in 58,87,203 differ from the 67 factors in 134,201: the 2p/3p aliquot rails send those first two pairs to (32,33) and (70,71) respectively, but neither operation preserves twin occupancy.

Replay: for each row n and each integer radix 2≤b≤n, set (a,c)=(floor(n/b),n mod b), retaining 1≤a<b and a²+c²=n. No larger radix gives two digits. The local 5 test can be replayed using the three k² classes 0,1,4.

## Transfer dictionary

- [998001 digit-carry atlas](https://github.com/eliottcassidy2000/math/commit/96b9ea6b26abf28b7f85cc99f40c7fdf4ed9c142): integer digit carry survives a modular projection and pins a common unit coordinate.
- [Ferrers two-axis component compression](https://github.com/eliottcassidy2000/math/commit/338485f5b0975246620a697b08bf2f98fb5ec9de): retain each component test, not merely a scalar total. Here two digit types disable complementary states on the *same* prime axis.
- [Golay triangular torus](https://github.com/eliottcassidy2000/math/commit/1da9c5b61cbd17d6a1ea66a7c41a78084631dcba): distinguish the geometry admitted by separately allowed arcs from the jointly feasible triangle. Here the local residue sets are the exact gluing data; intersect rather than multiply their marginal densities.
