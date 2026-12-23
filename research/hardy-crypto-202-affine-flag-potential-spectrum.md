# Full affine flag potential: exact radial spectrum and unique binary ambiguity

Cyclic session 14/223, source 000202, pinned release [random codes, position](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000202-random-codes-optimal-list-decoding/tex/position.tex). Read intro, idea, position, code, parameters. The source uses affine flag transversals and averages of their coincidence potentials. Here is the exact law for a complete affine flat, not a new general list-decoding bound.

Take an entire affine d-flat S over F_q, with named flag V_0⊂...⊂V_d and shells S_0=V_0, S_j=V_j\V_(j−1). Translate the origin, take coordinates adapted to the flag, and write the restricted linear form g=(g_1,...,g_d). Define t=min{j:g_j≠0}, or t=∞ for zero restriction. For λ>0 use the source's potential W=1+Σ_{M,|M|≥2} λ^(|M|−1) Pr(representatives of M have equal values).

**Theorem.** Put B=1+λ/q, A=1+λ. Then
```
W_t = 1 + ( B^(d−t) [ A^t + q−1+λ ] − q − λ(d+1) )/λ     (1≤t≤d)
W_∞ = 1 + ( A^(d+1) − 1 − λ(d+1) )/λ.
Pr(t=j)=(q−1)q^(−j),  Pr(t=∞)=q^(−d)
```
The values increase strictly in t, except W_1=W_2 for q=2,d≥2. W_∞>W_d. Thus the real potential recovers the first nonzero dual coordinate exactly over every odd field, and the sole binary merging is depths 1 and 2. No numerical precision assumption is needed for the symbolic result.

Proof. Let p_j(z) be the fraction of S_j mapping to z. For j<t it is a point mass at 0, for j=t uniform on nonzero symbols, and for j>t uniform on all q symbols. This follows by independently varying coordinate t in the latter shell. Sum the elementary symmetric polynomial for each z:
```
W=1+[Σ_z Π_j(1+λ p_j(z))−q−λ(d+1)]/λ.
```
For z=0 the product is A^t B^(d−t); for each z≠0 it is (1+λ/(q−1)) B^(d−t). At zero restriction there is one deterministic common value. This proves (1). Consecutive differences telescope:
```
W_(t+1)−W_t = B^(d−t−1) [(q−1)A^t − (q−1+λ)] / q.
```
Since A^t≥1+λ, equality occurs precisely when q=2,t=1. For zero versus t=d the difference is A^d−1>0. Counting restrictions gives the distribution. Averaging reproduces the source's exact mean 1+Σ_{s=1}^d binom(d+1,s+1)(λ/q)^s; all higher moments now follow from the d+1 point spectrum.

## Verification
Enumerated all forms on q=2,3,5,7 and d=1..4 at λ=q(q−1) or 2q(q−1). For each, constructed actual shells and integer-scaled polynomial products. 7,460 exact integer comparisons, 32 mean checks. No formal Lean build.

## Three archive transfers
- [Weil's many-height Ferrers determinant flag](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/weil-ferrers-flag-determinants-many-height-center-map.md): shell position is a first nonzero height; a binary collision is an actual information loss rather than equal rank.
- [Hadamard's all-depth Richelot factorization](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/hadamard-kummer-all-depth-marked-richelot-factorization-flag-recursion.md): keep the current flag, not a product of independent state guesses.
- [Heraclitus's Klein parallel flag spanning tree](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/heraclitus-klein-parallel-flag-spanning-tree-fano-schur-law.md): a weighted polynomial separates the named levels, with a concrete exception where the first two layers collapse.

This complements Fermat's full binary flat flag-tree work: the root potential is blind to precisely one adjacent pair of depths, even when the full flag is named. Changing to odd q removes that ambiguity. It does not settle arbitrary sparse subsets, the open prime adjacency issue, or a cryptographic security question.