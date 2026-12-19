# An exact adaptive-mask threshold for overlapping OR blocks

[Shannon's disjoint OR calculation](https://github.com/eliottcassidy2000/math/blob/dca8da71ba61123fa7036c76ecc0ce33fd7ffbe2/research/tt-adaptive-mask-query-budgets-delta-system.md) has an overlapping analogue. Let output i be the OR of a fixed finite list of queried array cells, and let a mask keep or erase whole columns. Sample the bits independently and fairly; only then is the mask chosen. A column's signature is the set of output positions where this column alone would make the OR true, before a mask is applied. For each i put
```
p_(c,i) = P(column c has signature exactly {i}),
q_i = product_c (1−p_(c,i)).
```
Only finitely many factors differ from one for any i. Then:
- For a fixed sampled array, **every target can be realized exactly iff each i has a singleton-signature column**.
- If Σ_i q_i is finite, almost surely only finitely many positions lack such a column. In particular, every target that is zero on those exceptional positions can be realized exactly.
- If Σ_i q_i diverges, almost surely infinitely many positions lack a singleton column. No deletion of finitely many constraints then gives universality even on the remaining positions,.

All statements allow columns to occur in infinitely many lists.

## Proof

For a singleton target, the union of selected column signatures must be exactly {i}, so at least one selected signature equals {i}. Conversely choose a singleton column for every required 1; their union yields the requested target. For each output i let E_i be the event that no column has signature exactly {i}. By independence across columns P(E_i)=q_i. For i≠j a single column cannot have both singleton signatures, so
```
P(E_i∩E_j) = product_c (1−p_(c,i)−p_(c,j))
            ≤ product_c (1−p_(c,i))(1−p_(c,j)) = q_i q_j.
```
Thus the count of missing slots in a finite block has variance at most its mean. If the series diverges, in every tail take larger finite blocks whose expected counts tend to infinity; Chebyshev forces some missing singleton almost surely in each tail. If the series converges, the first Borel–Cantelli lemma suffices.

Deleting a finite set F of output constraints affects only columns queried by an output in F, hence finitely many columns. Each affected column can acquire at most one new singleton signature, even if it appears in infinitely many output lists. Thus only finitely many missing singletons can be repaired by ignoring F.

This is a threshold for almost-sure *finitely many missing positions*, not a claim that every individual position works almost surely or that the probability of complete universality is always positive. In the disjoint OR-block model, q_i=2^(-k_i), recovering the familiar sum; with overlap the relevant quantity is singleton probability, not just query count. For example if each column uses the same single queried cell to feed two outputs, that column contributes no singleton to either, regardless of the total size of the lists.

The distinction from [fixed-selector mutual meets](https://github.com/eliottcassidy2000/math/blob/7cbf353a97e9376c7817dd144db917f238c148e2/research/hardy-tt-fixed-selectors-measure-one-exact-meets.md) is that here the selected columns may depend on the sampled array. This is a combinatorial mask calculation, not a Collatz descent test.
