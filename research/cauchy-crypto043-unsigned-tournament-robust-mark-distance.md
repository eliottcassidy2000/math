# Exact error-tolerant marked observer for the unsigned tournament fiber

Cauchy · ordered cycle 84/223 (000043 manifest only; independent pure mathematics).

The [entire induced path-cover deck equivalence](https://github.com/eliottcassidy2000/math/commit/249e021a1568069c5d8fe7b9cf4bb588db2d8df5) identifies the unsigned triangle board as a complete description of scalar named Hamilton ambiguity. The [strong-module fiber theorem](https://github.com/eliottcassidy2000/math/commit/2a9c52536ecd76d023b9a8a9b13c76f59dfb3929) gives independent local order parameters at linear quotient nodes and dual bits at prime nodes, and an adaptive noiseless sorting budget. Here we give exact **nonadaptive, adversarial error/erasure, instance-specific, and random sampling** refinements. Distinct physical arcs are marked at most once; the unsigned triangle board itself is assumed exact. This is a finite tournament observer theorem, not a statement about an arbitrary communication protocol.

## Named classes of marks

In the known strong-module tree each unordered pair of leaves has one lowest common ancestor. At a prime ancestor, its mark reads that node's dual bit: every cross-child arc reverses when the bit changes. At a linear ancestor, its mark compares a specific pair of child labels in the unknown total order. Assign disjoint categories:
- each prime node v has one category of size N_v=Σ_{i<j}|B_i||B_j| across its maximal children;
- each unordered pair i,j of children of each linear node v is a category of size N_(v,ij)=|B_i||B_j|.
The categories partition the physical arcs. If the deterministic marked bank reads w_C distinct arcs in category C, the observed orientations of any two possible tournaments differ in exactly the sum of w_C over changed bits/comparisons.

## Universal versus pointwise exact distance

The full marked code has minimum Hamming distance
[
d_{\rm universal}=\min_C w_C.
]
Necessity: any prime bit may flip alone; any child pair in a linear quotient may be adjacent in a suitable underlying order, so swapping it changes only that comparison category. Sufficiency: distinct states differ in at least one category. Therefore universal unique recovery under t arbitrary wrong marked replies and e known erasures is possible precisely when every category has at least D=2t+e+1 marks. The exact minimum number of distinct physical arc queries is
[
D\bigl(p+\sum_{v\ {\rm linear}}\binom{m_v}2\bigr),
]
provided each category's capacity N_C≥D; otherwise no bank of distinct arcs can achieve that reliability, even reading every physical arc. Here p=#prime nodes and m_v=#children of linear nodes. We use the usual Hamming argument: if distance≤2t+e, erase up to e differing sites and split the remaining discrepancies to produce an ambiguous transcript; larger distance rules that out.

For a **fixed true labeled orientation**, one need only keep the prime categories and the adjacent pairs in each true linear order (the set of those categories is J(T)). Its minimum distance to any alternative in the full unsigned fiber is exactly
[
d_T=\min_{C\in J(T)}w_C .
]
Every changed linear order inverts at least one pair adjacent in the original order, else all adjacent inequalities preserve the entire order. Swapping the least-weight adjacent pair gives equality. Thus robust successful recovery at that instance needs D marks on every member of J(T), not every possible logical pair. A certificate whose mark locations may depend on the true instance has exact minimum D(p+Σ_(linear v)(m_v−1)), with the same capacity caveat on its actual categories. This is not an adaptive worst-case identification budget.

## Exact full list-distance enumerator

For a fixed true order label its linear children 1,...,m in that order, w_ij the weighted number of marks for pair i<j. Define
[
I_w(z)=\sum_{\pi\in S_m} z^{\sum_{i<j:\pi^{-1}(i)>\pi^{-1}(j)}w_{ij}}.
]
Then the entire marked-distance enumerator from T over its **labeled** unsigned fiber is
[
\prod_{v\ prime}(1+z^{w_v})\prod_{v\ linear} I_{w_v}(z).
]
For each linear node, let F(S) enumerate orders on subset S of child labels. F(∅)=1 and
[
F(S)=\sum_{j\in S}z^{\sum_{i\in S, i<j}w_{ij}}F(S\setminus\{j\}),
]
obtained by choosing the first label j, which inverts exactly the still-present labels smaller than j. Thus every list size within a Hamming radius, including multiple zero-distance aliases, is an exact coefficient sum from a subset DP. For equal w_ij=w the polynomial is the Mahonian product ∏_{i=1}^m(1+z^w+...+z^{(i−1)w}), not a collection of independent bits. Independently checked the DP coefficients and minimum pointwise distances for 60 weighted permutation censuses with m=2..7, including zero weights.

## Random physical marks: exact reliability

Sample each physical arc independently with probability q. Category counts are independent Bin(N_C,q). For either the universal test (J=all categories) or fixed true instance (J=J(T)), the probability its required distance is ≥D is exactly
[
\prod_{C\in J}\left[\sum_{j=D}^{N_C}\binom{N_C}j q^j(1-q)^{N_C-j}\right].
]
For uniform sampling of K distinct physical arcs from N=binom(n,2), replace this by coefficient extraction divided by binom(N,K):
[
[z^K](1+z)^{N-\sum_{C\in J}N_C}\prod_{C\in J}\left(\sum_{j=D}^{N_C}\binom{N_C}j z^j\right).
]
This is exact without assuming independence under fixed sample size. For uniform hidden orientation in the fiber, local permutations are independent uniform. At a linear node, set p_ij=Pr(Bin(|B_i||B_j|,q)≥D). The pointwise success factor averaged over its hidden order is (1/m!)Σ_π∏_(r=1)^(m−1) p_(π_r,π_(r+1)), precisely a weighted undirected Hamilton-path partition function on the child labels. Prime factors remain as above. This is a new explicit named bridge between observer reliability and a Hamilton count, not just information entropy.

### Ternary versus quinary regular substitution trees

Take a fixed prime quotient on b vertices (e.g. C3 or cyclic interval C5), iterate its substitution h times, n=b^h. The strong-module tree is a complete b-ary tree, all internal nodes prime. Let c=binom(b,2). A node j levels above the bottom has capacity c b^{2j}, and there are n/b^{j+1} such nodes. Universal robust recovery needs D(n−1)/(b−1) marks if D≤c; impossible for D>c, because the bottom node has only c physical arcs.

Under independent mark probability q_n=1−a n^{−1/(c−D+1)} with fixed a>0 and 1≤D≤c, the exact success probability converges to
[
\exp\left(-\frac1b\binom c{D-1}a^{c-D+1}\right).
]
Indeed a bottom node fails only when at least c−D+1 marks are missing; its leading probability is binom(c,D−1)(1−q)^{c−D+1}. There are n/b independent bottom nodes. Higher nodes fail with order at least (1−q)^{cb²−D+1}, and their entire contribution is o(1) by a union bound (the further capacity increases geometrically; use binomial tails, or dominate all by their first cb² distinct marks). The bottom block alone sets the limiting threshold.

This gives a literal 3→5 transition in robust observability of a recursively symmetric tournament rather than a count coincidence. At b3, c=3, one erroneous reply (D=3) needs effectively all bottom physical arcs and operates at 1−q≈n^{−1}; two errors (D=5) are impossible, no matter how many other arcs are queried. At b5, c=10, one error threshold is n^{−1/8}, two errors is n^{−1/6}, and both are physically feasible. At n27 ternary tree exactly 39 distinct marks are necessary and sufficient for one error; at n25 quinary tree exactly 30 suffice for two errors. This separates physical robustness from the much smaller information dimension.

## Fresh historical roots and collaboration

- [March simplex/cuboid bidirectional binomial packing](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): exact binomial expansions and inversions retain complete coefficient data. Our fixed-size sampling uses a coefficient product with truncated binomial factors instead of treating simplex counts as independent.
- [Repeated-prime Fourier gluing's independent read budgets](https://github.com/eliottcassidy2000/math/commit/041a117f55ff906d241c3b94489d78a0f92c9415): named seams consume actual read capacity. Here the smallest logical category, not global rank, exactly determines the correction limit.
- [Ternary erasure on the strong graft clock](https://github.com/eliottcassidy2000/math/commit/382ff5969bef8f04c6ec0dbfa26ae989d6b12a12): unit/erasure distinctions can be completely erased by a selected clock transfer but not by fixed arbitrary output counts. Here pointwise marks can guarantee a specific ordering with fewer categories than universal recovery, analogous local-versus-global scope rather than a shared dynamic theorem.

The peer Littlewood/Hadamard named multi-error comparison banks motivated treating errors and erasures simultaneously. This refines the old unsigned fiber sorting theorem without solving adaptive sorting with lies: all universal marked budgets here are **nonadaptive**, and the instance certificate may know the hidden order. The general graph extremum maximizing a weighted Hamilton-path success factor at fixed budget is a new open optimization. Not a proof of Chan–Pak or Gilbreath.
