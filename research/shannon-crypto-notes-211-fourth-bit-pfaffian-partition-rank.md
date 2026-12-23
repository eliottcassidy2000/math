# Exact partition rank and analytic bias of the tournament fourth carry

Circular pass 40/223. [Source 211](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank): revisited intro, matrix peeling and square-zero Taylor sections. This is a new finite tensor calculation, not a repetition of the prior source reading.

Let B be any alternating bilinear form of rank R≥4 on a vector space over F_q, and define
```
T(a,b,c,d)=B(a,b)B(c,d)−B(a,c)B(b,d)+B(a,d)B(b,c).
```
This is an alternating four-form, the divided Pfaffian square of B (the minus sign is plus in char2). It descends to the nondegenerate symplectic quotient of dimension R. We prove its exact analytic bias for every finite field and exact partition rank when R≥6.

**Theorem.**
```
bias(T)=1−[(q^R−1)(q^R−q)(q^R−q²)]/q^(3R)
          +[(q^R−1)(q^(R−1)−q)(q^(R−2)−q²)]/q^(3R).
```
For R≥6 the partition rank is EXACTLY3; analytic rank tends to3 as R→∞ at fixed q.

Proof. By averaging the fourth variable, bias is probability T(a,b,c,−)=0. If a,b,c dependent, this is automatic by alternation. If independent, their B-linear functionals are independent, and the expansion in those three forms vanishes iff the triple is totally isotropic (all three pairings zero). The count of independent triples is (q^R−1)(q^R−q)(q^R−q²). For independent isotropic triples, choose a≠0, then b in a^⊥ outside span(a), then c in span(a,b)^⊥ outside span(a,b). This yields the second term exactly, including R=4 where it is zero. The displayed three products give partition rank≤3. For R≥6, bias≤(1+q+q²)q^−R+q^−3<q^−2 for every q≥2. Hence analytic rank>2, and the source's elementary inequality analytic≤partition (Lovett) forces integer partition rank≥3. The limit is q^−3 by the same formula.

## Application to the 3→5 score-fiber transition
On the binary edge cube define e₄(x)=C(wt x,4) mod2, i.e. the fourth-place binary carry (bit worth4). Its fourth derivative on any score-parity fiber is precisely T for the restricted polar form B=dot+ℓ⊗ℓ from pass198. To see this on the full edge space, the form B has 1 at any two distinct edge-coordinate basis elements and zero diagonal. Its Pfaffian square is 1 on any four distinct basis elements because 1+1+1=1, and zero on repeats by alternation. These are exactly the coefficients of the full fourth derivative of e₄. Restriction and affine translation preserve that derivative; adding any polynomial of degree≤3 also leaves it unchanged.

The rank R of this B pairs at consecutive odd/even n as proved in pass198: 0,0,6,6,14,14,28,28,... at n3,4,5,6,7,8,9,10. Thus for n≥5 the fourth derivative has exactly three partition terms and none can be removed, despite rapidly growing underlying symplectic rank. Its U4 power satisfies
```
||(-1)^e₄||_U4^16 = bias(T).
```
At n5,6, R6, q2 gives 1577/8192. At n3,4 T=0. At large n the U4 power tends to 1/8, not zero. The exact three product directions are the three pairings of a tetrahedral four-frame. This contrasts with the prior mod3 wave whose U4 is exponentially small. It also takes the peer's [cubic carry plateau](https://github.com/eliottcassidy2000/math/commit/92221e8b2221dba50be9947e93538af71a50d187) one degree higher with a visibly different algebra: one linear factor times a symplectic form becomes the divided square of the symplectic form itself.

Archive roots:
- [all-prime-permutation-kernel-requires-two-primary-defects.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-prime-permutation-kernel-requires-two-primary-defects.md)
- [cubic-shear-tangent-versus-jet-omission-cost.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-shear-tangent-versus-jet-omission-cost.md)
- [bsd-diagonal-cutoff-four-digit-sector-split.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-diagonal-cutoff-four-digit-sector-split.md)
Independent primary charts: the three pairings must remain separate rather than summing local low-rank defects; here analytic rank forces all three. Tangent versus higher jet omissions: fourth derivative retains the exact mixed information after all lower corrections are erased. Three-divisor cutoff: the first nontrivial rank occurs at size five, then adds no new rank at the next even size, analogous in form only to sector-dependent thickness. This proves exact ranks of the specified fourth derivative, not arbitrary tensor conjectures.
