# Exact entropy of a marked projective SL digit profile

[Hadamard's counts for honest clocks](https://github.com/eliottcassidy2000/math/blob/803502f32ea152c074e3b19245ef8b936f22d0ef/research/witt-clock-unequal-digit-budgets-exact-gluing.md) distinguish the active fixed coefficient degree from the full one. For **projective** SL clocks the same distinction survives, but there is a one-digit dyadic correction. Combine [Shannon's surjective projective stabilizer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e4ffedd102df9d3a6b657f7356c81c504960067/sources/witt-projective-special-linear-unequal-budgets-no-extra-loss.md) with the [pairwise endpoint criterion](https://github.com/eliottcassidy2000/math/blob/96fc22f519faf67effde555cf8a16956279d0c2f/research/witt-projective-unequal-precision-pairwise-gluing.md).

Let R=W(F_(p^m)), n be the rank, a=v_p(n), and assume the specified profile passes its tests. Let b be the residue degree fixed by the whole coefficient group, and b_j the degree fixed by the active group at digit j (allow the identity group and b_j=m). Count repaired **full projective tuples**, not frames and not exact SL scalar representatives. Having fixed a possible level-one tuple, the number of repaired full tuples visible through L which extend to the entire specified profile is
```
product_(j=2)^L p^[ (b_j-b)(n²-1) - delta(b_j,j) + delta(b,j) ].
```
Define delta(t,j) as follows:
- If a=0: zero.
- If a>0 and j−1<a+1: t.
- If p=2, a>0, and j−1=a+1: 1 if m/t is odd, otherwise zero.
- All other cases: zero.

With at least one literally fixed column, the projective ratio of two such frames fixes that column and has no scalar cocycle. The count then reverts to the honest SL formula with dimension n(n−r)−1 for r<n, or no freedom for r=n.

## Proof of a single digit

For a coefficient subgroup H with fixed ring S and residue degree t, its projectively fixed matrices over R_j are represented by GL_n(S/p^j) by Hilbert 90 for lines. The ones admitting an SL representative over R_j are exactly those with determinant in (R_j units)^n. By [the fixed-unit intersection lemma](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e4ffedd102df9d3a6b657f7356c81c504960067/sources/witt-projective-special-linear-unequal-budgets-no-extra-loss.md) these stabilizers lift surjectively, so any previous projective frame repair choice extends; for infinitely many levels use compactness.

A projectively fixed class reducing to identity can be written [I+p^(j−1)X] for X over F_(p^t), modulo scalar matrices; before the determinant test there are p^[t(n²−1)] choices. Its determinant is 1+p^(j−1) tr(X). If p∤n, powers impose no condition. For odd p and a>0, principal nth powers begin at p^(a+1), so before that digit tr(X) must vanish and starting there all choices pass. At 2 with a>0, powers also start at 2^(a+1), but at that first visible digit the condition is absolute trace-zero in F_(2^m). Restricted to F_(2^t), this is (m/t) times the trace to F₂. It removes one F₂ dimension exactly when m/t is odd. At later digits there is no constraint. These trace restrictions are invariant under adding a scalar matrix since n is divisible by p whenever a restriction occurs.

Apply this kernel count first with the active group at digit j. To count *tuples*, divide by the corresponding kernel for the full group: two lifts yield identical full clock tuples iff their ratio is projectively fixed by that full group. Reduction surjectivity for its SL-admissible projective stabilizer aligns previous representatives, so this division is by the kernel rather than by a group with nontrivial lower digits. The factors multiply.

## A visible dyadic discrepancy

Take p=2, n=2, m=6, whole coefficient group of order six and one anchor of order two or three. Suppose the other clock is read through the first digit only. At the second digit the two anchor choices allow 2^4 and 2^2 new tuples; at the third digit they allow 2^6 and 2^2. At every later digit they allow 2^6 and 2^3. Thus the order-three anchor loses one extra binary digit **only at the first square digit**. It is lost because [R:S]=3 is odd for that anchor and [R:S]=6 is even for the full group. This is an exact local count, not a global determinant-height estimate.
