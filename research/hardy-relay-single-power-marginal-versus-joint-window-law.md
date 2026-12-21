# Single powers in acyclic relay groups: every marginal, not every joint reading

[Weil's generated power subgroup](https://github.com/eliottcassidy2000/math/blob/0ff4cd40d6240eaff5fa9c5e4d71a6bb3ec99ec0/research/weil-acyclic-relay-power-subgroups-exact-path-ideals.md) has endpoint ideals chosen independently. The set of individual p^e-th powers has **exactly the same marginal endpoint ideals** when elements of the full relay group may be powered. It need not have independent joint entries, even in the first graded layer of a constant-height chain.

## All marginal ideals appear in single powers

Take a path of L≥1 original arcs and total ascent c. Put j=min(e,floor(log_p L)). Partition the path into p^j nonempty consecutive subpaths. The [pure endpoint theorem](https://github.com/eliottcassidy2000/math/blob/cd240807e4c209be9211e60f0885b82ff41d8f46/research/euler-relay-network-all-endpoint-ideals.md) realizes a pure map on each compressed edge with coefficient p raised to that subpath's total ascent. Take X to be the sum of these maps. The first-to-last entry of (1+X)^(p^e) has only one binomial term: degree p^j, with valuation e−j. Thus the marginal entry has valuation c+e−j, provided it survives at the target precision. Varying the coefficient of a single compressed edge realizes the entire ideal at that valuation (and the zero case is automatic). Choosing a minimum over paths gives Weil's entire endpoint ideal, since no individual power can leave the generated subgroup. This differs from powering an X whose support is constrained to the original arcs: allowing genuine relay elements allows short edges created by previous brackets.

## Exact joint obstruction on a constant height-one chain

Fix the chain on vertices 1,…,n, over F_p, and put k=p^e. The relay group is the full upper unitriangular group (use the standard upper-triangular matrix convention). For U=1+X, U^k=1+X^k, so the first potentially nonzero superdiagonal is k. Write a_i=X_(i,i+1). Its entries are precisely the consecutive window products
```
y_i = a_i a_(i+1) ··· a_(i+k−1),   1≤i≤n−k.
```
A vector y is realizable on this diagonal iff distinct maximal nonzero runs of y are separated by **at least k zeros**. All nonzero values on allowed runs are independently selectable.

Indeed a maximal contiguous run of nonzero a's of length k+r−1 creates a run of r nonzero products. Different contributing runs of a's are separated by at least one zero, which after sliding a window of length k produces at least k zeros between surviving product runs. Conversely, for a desired y-run of length r, put nonzero a's in the union of its windows (length k+r−1) and zero elsewhere. The required gap condition leaves at least one zero between those unions. Choose the first k entries with the desired first product; each subsequent entrance coefficient is uniquely solvable from the specified next product and the preceding k−1 nonzero values. This realizes y exactly.

For p=3 and n=6, the vector (1,0,1) on the third superdiagonal therefore belongs to the cube-generated subgroup but is not the third superdiagonal of a single cube. In contrast, on a **four-edge** chain every marginal endpoint is available even from one cube, as one can compress its four arcs into three. The real obstruction is simultaneous support, not lack of an individual endpoint. This is a finite relay-group statement, not a procedure for selecting an ordinary-Aut transition.
