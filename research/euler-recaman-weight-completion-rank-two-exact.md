# Rank-two free weights: exact completion counts over small fields

The [coloop criterion](gauss-recaman-universal-weight-completion-exact-coloop-test.md) treats large fields. For a rank-two free direction matrix one can drop that field-size hypothesis entirely and count the solutions for every target. Let q be an odd prime power, let b be the number of nonzero free columns, and group them by their q+1 projective directions with multiplicities m_L. For y in the free span, the number of all-nonzero assignments with weighted sum y is exactly

```
q^2 N(y) = (q−1)^b − Σ_L c_L + q Σ_(L containing y) c_L,
c_L = (q−1)^(m_L) (−1)^(b−m_L).
```

Here zero belongs to every line; a nonzero y belongs to exactly one. Zero free columns, if present, multiply the count by q−1 each. Thus only q+2 counts are needed to classify all possible targets, not an enumeration of (q−1)^b free assignments.

Proof: expand the equality constraint by additive-character orthogonality on the two-dimensional free span. The zero character contributes (q−1)^b. A nonzero character given by a linear form with kernel L contributes one factor q−1 for each free column in L and −1 for each outside, giving c_L. The q−1 nonzero scalar multiples of that linear form sum, with the target phase, to q−1 if y∈L and −1 otherwise. Grouping those terms proves the formula.

## The exact small-field exception for three distinct directions

For three free columns on distinct lines the vector system has a one-dimensional solution fiber, and each forbidden zero removes one parameter value. Two forbidden values coincide precisely when y is on the line of the *third* column: then a particular solution uses only that column. Therefore:
* q≥5: every y is attainable.
* q=3: precisely the targets on the three used lines are attainable. The two nonzero targets on the fourth line fail.

For all four distinct directions at q=3 the formula instead gives N(0)=0 and N(y)=2 for every nonzero y. Thus adding one direction can switch the forbidden set from a nonzero projective line to the origin. Both boards have no free coloop. In particular any pinned nonzero weight assignment producing target zero fails on the four-direction board, even though every single free-column deletion preserves rank. This illustrates exactly why the large-field condition cannot simply be dropped from the general coloop criterion.

This is an exact static circulation test; it does not assert a dynamic ordinary-Aut reset.
