# Finite common-prefix budgets: all linear banks reduce to replica blocks, nonlinear can beat them

The [rank polygon](https://github.com/eliottcassidy2000/math/blob/0d1974a80a5171248cb661664098b49570e204a5/research/ulam-optimal-common-prefix-entropy-rank-polygon.md) gives the sharp asymptotic entropy frontier for crossed linear marks. At a finite horizon there are two separate questions: can mixing linear rows across replicas close the integer-grid gap, and can a nonlinear report with the same entropy budget close it? The first answer is no. The second can be yes already in one replica.

## Exact finite optimum for linear reports

Let V be the input space over F_q, independent uniform replicas x_1,...,x_n, and marks v_i in V*, weights w_i>=0. Write A_i=(v_i(x_1),...,v_i(x_n)). For a linear report B with row space U⊂(V*)^n, the mutual information I(A_i;B) in q-ary units is dim(U∩W_i), where W_i=(span v_i)^n. The entropy is dim U.

Filter the dual by the first j replicas, E_j=(V*)^j ⊕ 0. Let U_j be the j-th coordinate image of U∩E_j. Then Σ dim U_j=dim U, by rank-nullity. In exactly the same filtration, the j-th coordinate image of (U∩W_i)∩E_j lies in U_j∩span(v_i). Summing its dimensions proves
```
dim(U∩W_i) <= sum_j dim(U_j∩span(v_i))  for every i.
```
Thus replacing the bank by the direct sum of the U_j (one block per replica) preserves total length and weakly increases *every* mark's information at once. No reweighting or optimization over marks is needed. The same proof on a supplied linear fiber applies to the restricted rows after translating the fiber to its kernel.

It follows that the integer-budget optimum for n replicas and L digits is exactly
```
max Σ_j w(F_j),  F_j flats, Σ_j r(F_j) <= L .
```
In fact a block sees exactly the marks in its span; replacing the block by the span of those marks retains all of them and cannot increase the cost. This is a finite integer allocation problem, not an assertion that the concave interpolation between its feasible points is exact. No nonlinear or arbitrary nonuniform source is covered by this coordinate-filtration proof.

## Strict gap with a one-bit *entropy* budget

Use one uniform binary replica V=F_2^4 and all 15 nonzero distinct linear marks, weight one each. A linear report of entropy at most one bit can reveal only one linear mark, and is independent of the others. Now use the deterministic nonlinear report with three symbols: one for x=0, one for x=e_1, and one for all other x. It has entropy
```
H(1/16,1/16,14/16) = 1/2 + (7/8) log2(8/7) < 1.
```
For every mark the two singleton reports supply one full bit conditionally, in total probability 1/8. The other outcome cannot subtract information because the unconditional mark is uniform. Thus the total mutual information is at least 15/8, strictly more than one. In fact eight marks have opposite values on the singled-out points and exactly 1/8, while seven agree and contribute an additional (7/8)(1-h_2(3/7)) apiece.

The alphabet distinction is necessary: a *binary-symbol* report, even randomized, cannot beat one for this example. Write t_v(b)=E[(-1)^(v·x)|B=b]. The binary divergence to a fair bit satisfies 1-h_2((1+t)/2)<=t^2 (the power series has nonnegative terms summing to 1 at t=1). Parseval on the uniform cube gives Σ_(v≠0)t_v(b)^2=Σ_x P(x|b)^2/P(x)-1. Averaging over b gives Σ_b Σ_x P(x)P(b|x)^2/P(b)-1≤|supp B|-1, since P(b|x)^2≤P(b|x). This proves the binary alphabet bound and explains why the three-symbol variable-entropy example does not violate it.

## Transfer and scope

The filtration is a *common* mark-preserving comparison in the sense of the [shared-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md), but compares finite-field ranks, not heights. The [archived weighted Hall budget](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/05-knowledge/results/kaczynski_weighted_hall_broadcast_dual_matroid_deficiency_20261214.md) likewise distinguishes purchased dimensions from number of named labels. Here the linear result is exact for arbitrary replicas, while the nonlinear gap depends on an entropy budget that permits a larger, skewed alphabet. Neither yields a source equalizer frame or interprets an actual Witt coefficient as uniform.
