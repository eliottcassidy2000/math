# Two-list signed score separation, with sharp geometric gap

Circular pass 43/223. [Source 214](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture): revisited intro, counting criterion and determinant/permanent splitting statement. Independent directed/signed analogue, not a new proof of the unsigned List 1-2-3 theorem.

**Theorem (Gram constraints).** Let nonzero vectors v_1,...,v_m lie in a real or complex Hilbert space, s=a+Σ_j y_j v_j, and let each y_j have any two distinct real or complex options. For arbitrary scalar targets α_j there is a simultaneous choice such that
```
|<v_j,s>−α_j| ≥ (1/2)|y_j^+−y_j^-|·||v_j||²
```
for every j, with inner product conjugate linear in first argument. In particular every constraint <v_j,s>≠α_j holds. No combinatorial counting condition is needed. The constant 1/2 is sharp.

Proof: choose a point in the finite product of lists maximizing Φ=||s||²−2Re Σ_j overline(y_j) α_j. Let δ be the nonzero difference to the other value at coordinate j. Changing it changes Φ by
```
2 Re(overline(δ)(<v_j,s>−α_j)) + |δ|² ||v_j||² ≤ 0.
```
Thus Cauchy–Schwarz gives the stated distance bound. In one dimension take v=1,a=−1/2,α=0,list{0,1}; either choice has modulus1/2, proving sharpness. Over any characteristic-zero field, the nonvanishing statement for real-style symmetric Gram data with positive definiteness interpreted through an embedding can be transported whenever such an embedding exists; the asserted quantitative theorem is over R/C only.

**Signed tournament/graph consequence.** Give each edge uv an arbitrary reference direction and two distinct real weights, and give each vertex an arbitrary initial score. Each chosen weight adds +y to u and −y to v. Then all adjacent scores can simultaneously differ by at least the difference between that edge's two list values. This follows with v_e=e_u−e_v, so ||v_e||²=2 and α_e=0. Moreover the selected extremal orientation of the centered two-valued edge increments is forced by the sign of the resulting score difference; ordering these scores gives an acyclic comparison state. In a complete graph this gives globally distinct real signed scores even for completely heterogeneous list pairs and initial scores. One-element lists fail in general, even for a single edge with matching offsets.

The difference from source unsigned edge weights is exact. In the unsigned model one variable moves both endpoint scores in the SAME direction; the forbidden difference uses a vector orthogonal to that motion, so the norm-maximizing proof cannot see the offending pair. In the signed model the update is its own forbidden-comparison normal (a positive semidefinite Gram matrix). The source's general two-spare-values theorem therefore reduces to ONE spare in this self-dual geometry; we are not improving it for arbitrary linear forms or proving unsigned list-two choosability.

Archive joins:
- [collatz-thirty-wrap-merger-side-fixed-thirteen.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-thirty-wrap-merger-side-fixed-thirteen.md)
- [collatz-first-drop-dyadic-tree-odd-pell-orbit-audit.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-drop-dyadic-tree-odd-pell-orbit-audit.md)
- [balance-a-sparse-alternating-form-by-anchored-projection.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balance-a-sparse-alternating-form-by-anchored-projection.md)
Petersen merger read: the binary side mark gains a quantitative margin here, rather than just different labels. Pell phase split: choose a signed branch before charging a local offset; the one-edge variation gives a deterministic sign certificate. Balance by projection: e_u−e_v lies already in the zero-sum divergence space, which is why the same norm controls every incidence comparison without extra star repair. The peer's [strong modulo score threshold](https://github.com/eliottcassidy2000/math/commit/8dec5c893ed35de50071e588662a9b2a8ffad06b) concerns discrete prescribed residues instead of real distinctness; the Gram principle separates adjacent signed score values simultaneously.
