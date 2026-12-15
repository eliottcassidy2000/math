# Exact denominator for a depth-constant angular switch bank

Let X be the balanced rank-two angular matrix at depth b, with character marks as rows, and use any nontrivial weight. Give every port of depth d the same integral weight w_d. On this subfamily the full denominator of X diag(w) X^(-1) is
```
max(0, max_(1≤d<b) [b−d−v_p(w_d−w_(d+1))]).
```
In particular the bank is integral exactly if w_d≡w_(d+1) mod p^(b−d) for every adjacent pair. This is an all-digit result on depth-constant banks; the [first-digit theorem for unrestricted banks](https://github.com/eliottcassidy2000/math/blob/06849724958ee2fa4f953adbde33080e6f91f9ef/research/scalar-angular-diagonal-bank-leading-denominator-code.md) is broader in support.

## Proof with named common ancestors

Use the [projective-line wave split](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md). The same normalized generators and alternating pairing may be used: relabeling the domain preserves a depth-constant bank, while signed unit changes in the range do not change its denominator. X carries the wave at tree depth t in port layer d to that same wave in output layer a=b+t−d. Each wave block is invertible, and the bank acts by w_d on that entire block. Therefore the conjugated operator has no off-layer terms, and on wave t in output layer a it acts by c_t=w_(b+t−a).

On that output layer, let E_t be the operator of averaging over the fibers of P_a→P_t, with E_0=0 and E_a=I. It projects onto the sum of waves through t. The output operator is therefore
```
Σ_(t=1)^a c_t(E_t−E_(t−1))
  = c_a I + Σ_(t=1)^(a−1)(c_t−c_(t+1)) E_t.
```
For distinct marks with deepest common ancestor at depth l, the corresponding entry is exactly the partial sum of (c_t−c_(t+1))/p^(a−t) for 1≤t≤l; if l=0 the entry is zero. Each l=1,…,a−1 is attained by a pair, since every nonterminal fiber branches. Consequently all off-diagonal entries lie in p^(-D)Z_p if and only if each successive summand lies there: take the difference of adjacent partial sums. The diagonal differs from the last such sum by the integer c_a, so imposes no further test. Substituting d=b+t−a gives a−t=b−d; the deepest output layer already tests every adjacent pair. This proves the formula without assuming the averaging projections are integral.

For example at depth b=3 the two differences must be divisible by p² and p respectively. An integer step at the deepest port saves one denominator digit through every compatibility test, but costs one unless the step is a multiple of p. Equivalently the largest depth-constant integral bank is itself the incoming-depth order of a b-mark chain. This is a scalar operator comparison; it is not a Lean projective lift or a claim about arbitrary banks.
