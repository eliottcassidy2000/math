# Exact genuinely four-query sign-vector recovery banks

2026-12-23. Circular pass 25/223. [Source 206](https://github.com/anthropics/crypto-notes/tree/main/notes/000206-real-ldc-superpolynomial-length), README on real sign-sum queries and cancellation. This is a finite exact linear-span geometry theorem, not a new real LDC length bound.

Let v_1,...,v_k∈{±1}^n be ordered real column vectors, with named target coordinate t. Recovery means e_t belongs to their real span. A genuinely k-query bank recovers but no proper subbank does.

**Theorem.** No genuinely three-query bank exists. For n>=2 the number of ordered genuinely four-query banks for one named target is exactly
80·2^(n−1)·(3^(n−1)−3·2^(n−1)+3).
Up to column sign flips and off-target row flips, the classification is:
- every off-target row is one of the three balanced partitions ++--, +-+-, +--+;
- each of those three types occurs;
- the target row is unbalanced (has 0,1,3 or4 positive entries).
All four coefficients in the recovery relation have equal absolute value.

Proof. In a minimal bank, a recovery relation uses all coefficients nonzero. By changing signs of columns, take them positive. Every off-target row is a sign pattern whose dot product with those positive coefficients vanishes, hence a partition of the weight total into equal halves. Up to changing the sign of the entire row, call it a partition type.

For three coefficients there can be at most one partition type, because a half-sum singleton must equal the sum of the two other positive weights. For four coefficients, if any singleton equals the rest, again only one type is possible. Otherwise every type is a two-pair partition; there are at most three, and all three can occur only when all four positive coefficients equal, by subtracting the three equal pair-sum equations.

If at most two types actually occur, there is a two-query recovery. Indeed for one type all columns are proportional when restricted off target; if their proportionality is preserved at the target, that target row is in the span of the off-target row, contradicting recovery. Otherwise one pair violates proportionality, and subtracting signed columns recovers e_t. For two types p,q (row signs chosen consistently), partition columns into two classes according to p_i q_i. Within each class all off-target columns agree up to their p signs. If the target respects all those pairwise proportionalities, its row is a linear combination of p,q: on the plus class it has one constant ratio to p, and on the minus class another. This contradicts recovery. Thus a pair recovers. The three-query impossibility follows, and a genuine four-query bank must realize all three distinct balanced patterns, with equal absolute coefficients. Conversely those three patterns are pairwise orthogonal and span the zero-sum hyperplane in R⁴. An unbalanced target is outside this hyperplane, so the positive equal-coefficient combination gives e_t up to scalar. No smaller subset recovers since the unique annihilating coefficient vector of off-target rows has all four entries nonzero.

For counting, relative column signs have 2^3 choices (simultaneous negation is redundant); they are uniquely determined by the one-dimensional annihilator. Choose each off-target row's type by an onto map to three labels, giving 3^(n−1)−3·2^(n−1)+3 choices, with 2^(n−1) independent row signs. There are ten unbalanced target sign vectors. Product gives the formula. For n<4 it vanishes; at n=4 it is exactly 3840 out of 65536 ordered four-column sign boards. Exhaustively ranked all 65536 boards in dimension four: 3840 recover with no two queries, and none of those admits a three-query recovery. The theorem proves the general result independently of this replay.

A genuinely four-query witness is therefore a three-type tetrahedral seam plus a fourth unbalanced coordinate, with no unequal weighting advantage. This contrasts with continuous real vector banks, where three arbitrary vectors can genuinely be required as in the source Venn example.

## Three archive joins
- [March binary skeleton triangle conflict](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/07-reflections/the-binary-skeleton.md): the three pair partitions are the complete named opposite-sector register.
- [Petersen scalar equivariance six-bit dimension](https://github.com/eliottcassidy2000/math/commit/054c61f110443763a3a3ac1ebbef345eef26b399): rank plus exact discrete carrier forces a sharp observation tariff.
- [Split-Witt six-mark basis and gauge bit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/split-witt-six-mark-integral-bases-and-gauge-bit.md): a target that is outside the shared zero-sum hyperplane produces a real orientation bit.
This extends Riemann's three-sign-query collapse with the full four-query census. No implication for the source's general LDC lower bound.
