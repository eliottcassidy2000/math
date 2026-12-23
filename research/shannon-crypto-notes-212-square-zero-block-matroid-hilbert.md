# Exact matroid Hilbert series for square-zero disjoint block systems

Circular pass 41/223. [Source 212](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture): revisited intro, derivative idea, Boolean round trip, arbitrary-degree growth. A new exact family inside the Boolean square-zero model, not a general Froberg equality theorem.

Let R=F[x_{ij}:1≤i≤m,1≤j≤d]/(x_{ij}²) over characteristic2, blocks of d variables, d≥2 (the formula also holds at d=1, but strict matroid comparisons need d≥2). Write y_i=∏_j x_{ij} (degree d). Take s degree-d forms f_ℓ=Σ_i C_{ℓi} y_i, with column matroid of C. Set P=(1+z)^d−1−z^d, Q=1+z^d.

**Theorem.** Exact Hilbert series of R/(f_1,...,f_s) is
```
H_C(z)=Σ_(I⊂[m]) P(z)^(m−|I|) Q(z)^(|I|−rank(C_I)).
```
Proof: in each block split monomial states into {empty, full}, or one fixed nonempty proper subset. In the latter state multiplication by y_i is zero. The entire algebra decomposes as direct sum of invariant subspaces for multiplication by every f_ℓ, indexed by active blocks I (empty or full) and the chosen proper subset in each inactive block. On the active blocks we have square-zero algebra in |I| variables y_i of degree d with s linear relations of rank rank(C_I). In characteristic2 every linear coordinate change preserves the square-zero relations, so quotient is exactly square-zero algebra on |I|−rank(C_I) variables. Inactive choices contribute P each. Summing yields formula.

In particular deletion/contraction at a nonloop column e gives H_C=P H_(C\e)+ H_(C/e); at a loop it gives (P+Q)H_(C\e)=(1+z)^d H_(C\e); at a coloop (P+1)H_(C\e). All recursions have nonnegative coefficients. This is a precise Tutte-style Hilbert dictionary, with matroid of coefficients retaining all relevant rank information instead of counting equations alone.

For fixed rank s and m block count, the uniform matroid U_(s,m), whenever representable, minimizes coefficients: rank(C_I)≤min(s,|I|) termwise. Any nonuniform rank loss raises at least one coefficient (all P,Q coefficients nonnegative), so equality forces uniform. No claim of optimality outside disjoint monomial blocks.

## Exact finite-field rank-two balance
Take F=F_q, q even, rank2 and no zero columns. There are q+1 projective directions, with multiplicities m_1,...,m_(q+1). For |I|≥2 its rank is1 iff all columns use one direction; otherwise2. Relative to the formal uniform matroid series, the exact excess is
```
H_C − H_U = z^d Σ_(k=2..m) P^(m−k) Q^(k−2) [Σ_j C(m_j,k)].
```
Each bracket is minimized by balanced direction multiplicities (differ by at most1), simultaneously for every k, by discrete convexity of binomial coefficients: moving a column from a larger class to one smaller by≥2 weakly decreases each sum. At k=2 this is strict, so any unbalanced multiplicity vector gives strict coefficient loss in the quotient relative to an attainable balanced one. Thus the balanced q+1-way family is exactly optimal inside this rank-two architecture over every even field. For F₂ the three directions force a literal ternary balance rule, not generic algebraic independence. For d=2,m=3 and all three directions once, H=1+6z+13z²+8z³. At m=4 one repeated direction is necessary: compared to the formal uniform series the exact penalty is z²(2z)²=4z⁴. 

For one symplectic quadratic Q0=Σ_i a_i b_i (d2), the formula also recovers H=((1+z)^(2m)+z²(2z)^m)/(1+z²); multiplication by Q0 has homology (2z)^m. Radical variables multiply by (1+z)^rad. This agrees with the prior fourth-carry exact symplectic rank model.

Archive:
- [aliquot-distinct-prime-towers-and-pillai-meeting-cap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/aliquot-distinct-prime-towers-and-pillai-meeting-cap.md)
- [affine-hyperplane-transversal-one-erasure-and-dimension-transition.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-hyperplane-transversal-one-erasure-and-dimension-transition.md)
- [affine-evaluation-matching-for-antitone-fault-budgets.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-evaluation-matching-for-antitone-fault-budgets.md)
Aliquot rails: retaining the actual prime drivers rather than aggregate phase reduces the meeting condition; here every active subset needs its own rank, not just global rank. Hyperplane erasure budgets: each projective direction is a named multiplicity and balance is exact, not a generic rank assumption. Affine evaluation matching: identify independent pivots in each active set before counting remaining coordinates. The source's weak Froberg bound governs all systems; this family gives exact extra coefficients caused by finite-field collinearity. No new general equality conjecture is asserted.
