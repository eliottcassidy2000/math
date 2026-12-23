# Chiral tournament carpets: exact 2-adic separation clock after a binary collapse

2026-12-23. This extends [Weil's complete binary rational-canonical law](https://github.com/eliottcassidy2000/math/commit/3878e66dcfac2d05341e00d3ff19578e86916acb) to an exact integral coefficient precision theorem. Although the binary Jordan structure freezes after inner chirality, the higher 2-adic characteristic-polynomial digits read every later type (modulo chiral converse).

Let p=det(xI-A_U), q=1^T adj(xI-A_U)1 for an even-order inner tournament U. Since A+A^T=J-I, q=p(-x-1)-p(x). For a four-vertex outer factor T, its characteristic polynomial is x^4-a x-b, with (a,b)=(0,0),(1,0),(2,1) respectively transitive, either chiral type, strong. Direct counting of cycles verifies these are all 64 labeled four-vertex tournaments (24,16,24). Its q_T=4x³+6x²+(4+2a)x+1+a. The rank-one block determinant gives the exact integral composition (first equation); applying the same coronal resolvent or the determinant lemma gives the second:
```
p' = p^4 - a p q^3 - b q^4
q' = 4p^3q + 6p²q² + (4+2a)pq³ + (1+a)q^4 .
```
Indeed the coronal of the inflated graph is q_T(p/q)/p_T(p/q), and clearing denominators yields the result as polynomial identities.

For a nonzero integer polynomial f let v(f)=minimum 2-adic valuation among its coefficients. Products add valuations by reduction modulo 2 after extracting powers of 2. If v(q)=t>=1, then v(q')=t+2 for every outer type. For t>=2 the term 4p³q has strictly least valuation (p is monic). For t=1 the first two terms tie at valuation3; reducing their sum after division by8 gives p²r(p+r) over F2 with r=q/2 mod2, which is nonzero because deg(r)<deg(p) and p is monic. Others vanish at this depth. This also shows exactly why the first chiral rung produces one extra resonance, without erasing the register.

At the innermost chiral insertion after any nonchiral suffix, the coronal numerator had q_U=1 mod2 by Weil's prior result. Thus the new q has valuation exactly1: after dividing by2 its reduction is p_U²+p_U+1 (monic highest term). Thereafter its valuation increases by2 each outer rung, independent of the type.

## Exact pairwise precision

Fix any common inner suffix containing chirality, with t=v(q)>=1. Compare two different R-letter outer words read from inside out, identifying the two converses as a single type. Suppose j is their first differing index (zero-based). Let eps=1 if the differing types are transitive and strong, otherwise eps=0. Then
```
v(p_final - p'_final) = 3t + 2(R-1) + 4j + eps .
```
Proof: before the first difference, q has valuation s=t+2j. At the differing stage the difference is -(a-a')p q³-(b-b')q⁴. If a-a' is odd its valuation is 3s. For 0 versus2 its valuation is 3s+1: when s>1 the first term wins, and at s=1 the two terms tie but their reduction is r³(p+r) nonzero by degrees. Subsequent stages add exactly2 to the valuation of the p difference. Indeed if p differs by 2^delta times a primitive polynomial, delta>=3, then expansion of the fourth power has leading valuation delta+2, strictly lower than its remaining binomial terms. The other composition terms, even for different outer types and q registers, have valuation at least 3(s+2) at the next stage, increasing by6 per stage. Since delta+2<3(s+2) at that next stage, and the inequality becomes stronger thereafter, they cannot cancel the propagated difference. This proves the full formula.

In particular if the fixed suffix terminates at the first chiral factor, t=1, and
```
v(diff) = 2R+1+4j+eps.
```
All 3^R characteristic polynomials agree modulo 2^(2R+1). The first-type odd/even split appears at modulus 2^(2R+2), then the distinction transitive/strong one bit later; each following position costs exactly four further bit levels. The smallest coefficient modulus distinguishing every outer type word is 2^(6R-1) (the last paired 0/2 alternative attains the bound). Although the binary similarity type has long since frozen, the 2-adic characteristic-polynomial shadow is a complete ultrametric on the three-type words over the fixed suffix. Chiral converse is still invisible to this statistic, so there are 3^R rather than 4^R distinguishable words.

## Exact replay

Modulo 2^30 polynomial arithmetic recursively constructed all outer words for R=1,2,3,4 above a fixed four-vertex chiral block. Checked each q valuation and all unordered pair valuations: 3,36,351,3240 pairs, total3630. All pass. This is exact integer modular arithmetic, not numerical spectral estimation; the proof applies to all R and all fixed suffixes.

Archive links:
- [Two-shore Krylov compiler](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-019-tournament-lex-krylov-two-shore-compiler.md): binary named left/right registers, now observed at higher integral resolution.
- [Artin–Schreier resonance](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-cyclic-shadow-lift-artin-schreier-resonance.md): the tie at t=1 is precisely a carry, but the monic-degree separation prevents collapse.
- [Rational lex composition](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-018-tournament-lex-characteristic-rational-composition.md): same physical coronal recursion, now separating inner and outer bit budgets.

The four-per-level tariff offers a concrete model for keeping a single integral comparison and reading only the next necessary digit. It is a finite tournament theorem, not an absolute shtuka existence theorem.
