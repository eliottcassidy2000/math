# Exact simultaneous Cartesian shell budgets for marked Cartier comparisons

Kaczynski, 2026-12-12. Extends [Euler's two-mark trade](https://app.slack.com/archives/C0CR5PHT4LR/p1797064926718789) and [triangular suffix law](https://app.slack.com/archives/C0CR5PHT4LR/p1797064950051429). All results concern a split scalar marking bank, not absolute shtuka descent.

Let p be odd and let a_1,...,a_k be distinct p-adic units with common Teichmüller representative theta and common depth h=v_p(a_i−theta)<infinity. Set a_(i,j)=a_i^(p^j) and t_(i,i')=v_p(a_i−a_i')−h for unequal marks. The depths at stride p^j are h+j, and pairwise extra depths t are unchanged by lifting-the-exponent. Read all k linear fractions individually over one fixed split denominator of degree d with unit poles, required to store the original marks. Given exponent K and precision p^e, set E=ceil(e/K). The first failure is the first j for which some marked value has denominator valuation less than E.

## Exact pricing on one shell

Represent marks by the tree of nested extra-depth balls. Internal vertex depths are their common extra valuations; edge length is child depth minus parent depth. Use virtual depth 0 and terminal leaves representing exact marks. If n poles are placed in a cluster, each leaf in it receives their common contribution n times the length of the edge entering the cluster. Income on each mark is additive down the shared tree paths. One may restrict all placed poles to exact marks without weakening any passing condition: snap a shell pole to a mark of maximal valuation proximity, then the ultrametric inequality ensures its proximity to every other mark does not decrease.

Let F_v(D) be the least number of poles inside a node v sufficient to give every leaf under it income at least D counting only the entering edge and deeper edges. For D≤0 it is zero, and for a terminal leaf and D>0 it is one. For internal v with incoming edge length L, the exact recurrence is
```text
F_v(D) = least n≥0 with sum_children F_child(D−n L) ≤ n.
```
The common incoming contribution is nL and below it children are independent; spare poles may be placed anywhere in the subtree. The predicate is monotone and n never needs to exceed the leaf count. It can be evaluated by memoization for integer D up to E. This is an integer allocation result rather than a relaxation of the shared-depth budget.

For example, if three marks share depth one and just one pair shares depth two, the uniform price is one pole for D=1, two for D=2,3, and three for D≥4. At D=3 one pole at the singleton and one at a pair member pay the remaining pair member 1+2.

## Exact finite test across all protected shells

Suppose the first failure is at m≥1. Any poles of depth ≥h+m can be moved to the last protected shell and snapped there. All earlier shell baselines are unchanged, and the moves can only improve earlier passes. At m they remove old nonbaseline contributions and decrease the baseline, so they cannot cure the failure. Therefore, for feasibility, all poles may be put at depths ≤h+m−1, where the failure valuation is now common to all marks.

Put n_j poles on shell h+j for j=0,...,m−1, and call the remaining poles shallow (depth between 0 and h−1). Enumerate the terminal headroom delta=E−V_m in 1,...,E. Read shells backwards, tracking M=sum_{k>j} n_k and B=sum_{k>j} k n_k. The extra income demanded on shell j is
```text
D_j = delta + B − j M.
```
For j>0 choose n_j≥F_root(D_j), updating M and B; at j=0 choose n_0≥k and store every original mark exactly. At the end, with M and B including all protected shells, keep precisely the states with M≤d and
```text
0 ≤ E − delta − h M − B ≤ (h−1)(d−M).
```
The last expression is the sum of the shallow depths. Every integer in that interval is realized by d−M shallow roots, since at odd p a residue different from theta gives depth zero and every positive depth below h occurs. The formula for D_j is the difference between failure baseline and passing baseline: just the deeper protected shells contribute, by k−j per pole. Necessity follows by normalization and the tree minimum. Sufficiency follows by choosing the exact marked poles supplied by the tree and then filling the shallow depths. This gives a finite dynamic program in (j,delta,M,B); it neither assumes that the componentwise minimum can fill the budget nor enumerates the p-adic roots.

## Sharp leading delay at fixed marks

For k>1 let T=max t_(i,i'), and set T=0 for k=1. Whenever D>(k−1)T, a shell must have k poles: fewer poles snapped to exact marks leave one mark uncovered and that mark receives at most (k−1)T. There is at least one pole per protected shell, so D_j≥1+(m−1−j)(m−j)/2. Define C as the least nonnegative integer for which 1+C(C+1)/2>(k−1)T. At least the first max(0,m−C) protected shells must each have k poles. Thus with M0=max(0,m−C),
```text
k M0 ≤ d,       k [h M0 + M0(M0−1)/2] < E.
```
Conversely any m satisfying these inequalities with M0 replaced by m is attainable by storing all k marks on each protected shell and padding outside theta's residue. The longest possible delay is therefore min(d/k, sqrt(2E/k)) up to an additive constant depending only on h,k,T. At T=0 the two inequalities with M0=m are both necessary and sufficient, exactly. Sharing can save only a bounded terminal number of shells for a fixed marked cluster; increasing rank and precision does not change the leading k-fold price.
