# Fault distance and exact alias counts for the Project 04 closed-point norm bank

Extend the [closed-point norm register](https://github.com/eliottcassidy2000/absolute-shtuka/blob/271217217e0cd7ed194ca74994f85f518c596087/notes/project04-closed-point-norm-evaluation-register.md). Over comparison field F_Q, Q=q^b, write d_i=a_i/gcd(a_i,b) and g_i=gcd(a_i,b) for the degree and number of factors above the i-th distinct degree-a_i closed point. Each norm reports whether at least one of its g_i comparison factors divides the marked polynomial P of degree <r. The various factor lists are pairwise coprime.

## Exact distance for origin decision under report faults

Sort the effective degrees d_(1)≤…≤d_(m). The Hamming distance from the all-zero norm report to the closest nonzero P is
```
m − max{ j : d_(1)+…+d_(j) ≤ r−1 }.
```
Indeed vanishing of j norms requires P to contain one factor of each of j distinct points. The degree lower bound is the sum of the corresponding d_i. Conversely take a product of one factor of each selected point. This product has no factors above any unselected point; it realizes exactly the selected set of vanishing norms.

Thus e report errors and s marked erasures are tolerable iff r≤Σ_{i=1}^{m−D+1}d_(i), D=2e+s+1≤m. Report magnitude beyond zero/not-zero is irrelevant for this origin decision, since the origin's report is the zero word. This is sharp *also as a rank cap for arbitrary linear input maps of the same norm types*: an adversary picks the m−D+1 cheapest norm tests and one comparison factor per test. Their combined maps impose at most the sum of their d_i independent F_Q-linear equations. If r exceeds that sum, some nonzero input passes those tests and differs from the origin in at most D−1 reported positions. The closed-point construction attains the sharp bound simultaneously for all comparison degrees for which there are enough named, distinct points. This does not price recomputing a norm from unreliable coordinates.

For the [five F₂ norms](https://github.com/eliottcassidy2000/absolute-shtuka/blob/271217217e0cd7ed194ca74994f85f518c596087/notes/project04-closed-point-norm-evaluation-register.md) of types (3,3,4,4,4), the distances at rank 9 over F₄,F₈,F₁₆ are (2,2,1). The simultaneous rank cap is 6 with one erased report and 3 with one wrong report.

## How many nonzero passing aliases when the rank cap is crossed?

For `A_i⊆{1,…,g_i}` a nonempty selected set of split factors, inclusion–exclusion gives the exact count of **nonzero** polynomials passing every norm:
```
Σ_{1≤j_i≤g_i} ∏_i [(-1)^(j_i+1) binom(g_i,j_i)]
          · (Q^max(0,r−Σ_i j_i d_i) − 1).
```
For fixed choices of j_i distinct factors per norm, the product is monic of degree Σ j_i d_i, so its multiples below degree r form a vector space of dimension max(0,r−Σ j_i d_i). Apply inclusion–exclusion to the union of divisibility conditions within each norm, then multiply the indicators. The subtraction removes the zero polynomial from every summand. In the first sliver `r=Σ d_i+δ, 1≤δ≤min d_i`, nothing can divide P from a second factor within any one point. The passing pencils are disjoint off zero, and the exact count is **(∏g_i)(Q^δ−1)**. In particular at rank 10 the F₁₆ five-norm bank has *960* nonzero aliases, from 64 mutually disjoint pencils off zero.

The [Gilbreath fresh-label frontier](https://github.com/eliottcassidy2000/math/blob/ad53cabde311c644af23e1f3b33ff5cea3611c88/research/gilbreath_288_mod192_multiple_lies_and_fresh_retention.md) suggests pricing only the distance to the decision boundary. The [Golay rank registers](https://github.com/eliottcassidy2000/abstract-structures/commit/7e1b8f2a6ff0dbf95cc2afbd8229ebfe0bba1f79) separate detection from recovery, and the [Ferrers carry fibers](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) suggest counting the ambiguity fiber rather than describing just one counterexample. This is still a finite comparison-field construction, not a universal coordinate test, a Lean rebuild, or a global shtuka.
