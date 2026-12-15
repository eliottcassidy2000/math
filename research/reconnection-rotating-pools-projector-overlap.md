# Rotating pools can erase partner evidence

The [fixed-partition pooling law](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md) says r bins retain exactly r−1 of the q−1 variance units per draw pair. If partitions change across draws, the correct currency is overlap of the corresponding conditional-expectation subspaces, not just the number of bins.

**Exact finite theorem.** Let X_1,…,X_k be independent with common full-support law p on q labels. At time t report only the cell A_t of a predetermined partition P_t containing X_t. Define the unpooled, conditionally centered partner score
```
B = sum_(t<u) (1[X_t=X_u]/p(X_t) − 1).
```
Let Q_t be orthogonal projection in L²(p) onto the mean-zero functions constant on the cells of P_t. For the pooled data Y=(A_1,…,A_k),
```
Var(E[B|Y]) = sum_(t<u) tr(Q_t Q_u).
```
In fact the t,u part of E[B|Y] is p(A_t ∩ A_u)/(p(A_t)p(A_u))−1. Squaring and averaging gives sum_(A,C) p(A∩C)^2/(p(A)p(C))−1. This equals the projection trace by taking normalized cell indicator bases, then removing the common constant. Distinct pair terms are uncorrelated, even when they share one draw, by conditional centering. The original variance is binom(k,2)(q−1). These computations identify the exact second moment of the projected score; no total-variation limit for a rotating design is asserted.

**Optimal reuse at a fixed per-read budget.** Each pair contributes at most min(r_t−1,r_u−1) for r_t and r_u bins. Equality holds exactly when the smaller centered subspace is contained in the larger, i.e. the finer partition refines the coarser one. In particular for a constant r, attaining the fixed-bank variance requires the *same* partition at every time, up to bin names. Opposite extreme: a pair contributes zero iff the two reported cells of a single p-label are independent. For uniform labels in a product of two sets, the two CRT-coordinate partitions are an explicit instance. A uniform six-label board using parity on k_1 draws and mod 3 on k_2 draws retains exactly binom(k_1,2)+2 binom(k_2,2) of the 5 binom(k,2) variance units. Every cross-bank pair loses all partner evidence, even though the two residues jointly identify a label if supplied on the *same* draw.

**Fresh random bins square the retained fraction.** For uniform labels and independently randomized r-bin partitions with a permutation-invariant law, observed by the reader, E[Q_t] is ((r−1)/(q−1))I on centered functions. To see this, the full expected matrix commutes with all permutations, hence has constant diagonal and constant off-diagonal entries. Its constant eigenvalue is zero and its trace is r−1. Independence now gives E tr(Q_t Q_u)=(r−1)^2/(q−1). The expected retained fraction is therefore ((r−1)/(q−1))², whereas drawing *one* random partition and reusing it retains (r−1)/(q−1). Numerically checked CRT orthogonality on six labels and averaged all twenty named balanced binary partitions there: the cross-trace mean is 1/5, as predicted.

The calibration score in the fixed-partition note is simpler: write its centered single-label function as a(i)=q−1/p(i). Its projected variance is sum_t ||Q_t a||², and its covariance with the pooled partner score is still zero. Thus reuse matters for pairing even when calibration is unaffected by rotation. Compare the [four-tournament alternating pair bit](four-tournament-two-arc-selectors-paley-19-163.md): jointly readable labels and separately readable marginals are different experiments.
