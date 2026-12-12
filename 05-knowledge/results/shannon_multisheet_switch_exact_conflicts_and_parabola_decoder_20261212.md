# Multi-sheet switch codes: exact degree, composite palettes, and a parabola decoder

This extends [Euler's cyclic multi-sheet switch chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797041003960819). There are q≥3 sheets and m columns in row-major order. A word a∈(Z/q)^m cyclically shifts each column independently. It gives a permutation of qm distinct positive gaps in the cycle-tile model. A clash is two adjacent nonempty blocks occurring in opposite order, comparing them as sets.

For **every** q≥3, the clash graph of the chart has degree q−1+qm(m−1). Its largest compatible family is between q^(m−1−ceil(log_q m)) and floor(q^(m−1)/m), with equality in the upper bound at m=q^s, even for composite q. If q is prime, upper equality is possible only at these powers by divisibility.

For **odd prime q**, a second, quadratic syndrome corrects an arbitrary one-interval error in the chart (even with an unknown global rotation), not just detecting it. At m=q^s the code has q^(m−1)/m² words, whereas the correcting sphere bound is q^(m−1)/(m²−m+1). The ratio tends to one. This is capacity in a specified chart, not an unrestricted tournament claim.

## Physical clash and cyclic boundary

By relabelling columns reduce to comparing a relative word δ with the identity. Suppose a source interval A|B is replaced by B|A. Let the source and target starts be a,b, and lengths be L,M. In a given column let k,l be the counts in A,B; let r_a,r_b be the first rows occupied by that column in windows starting at a,b (use the first possible row even if the window stops early). Whenever both blocks use the column, their respective nonempty row sets are proper, and matching labels gives the two congruences

    δ = r_a−r_b−l = r_a−r_b+k mod q.

Thus every column shared by the two blocks is fully occupied in their union. A block whose length is not a multiple of m fixes its start column, since the excess columns over its uniform count form one nonempty proper cyclic arc. If both lengths are nonmultiples, the congruences for the two starts give L+M≡0 mod m.

If both blocks have length at least m, all columns are shared, so the union is the whole chart. The starts then coincide and the two lengths must be multiples of m; this forces a nonzero constant δ, and every nonzero constant rotates the whole chart. If both lengths are shorter than m their sum is m and their column sets partition the circle; matching the two windows gives one constant value on B's columns and one less on A's. If only A is shorter than m (exchange names and reverse δ if needed), B uses every column. When M is not a multiple of m, the union length is a multiple of m and the shared columns must be full, forcing the whole chart; this would contradict the start-column condition with a nonmultiple M. Hence M=(q−1)m and a≡b mod m. Matching B's rows gives δ equal to one constant plus 1 on the short block's cyclic column interval, and the same value indeed matches A. Conversely a proper cyclic interval can be realized using the two length-m windows starting at its two column endpoints, swapping their two blocks. For these starts one may choose the base rows among 0,…,q−2; their differences cover all residues for q≥3, so every constant offset is achieved. Changing which interval is called the first block replaces +1 by −1 and adjusts the constant. This proves the clash classification.

Take cyclic differences d_i=δ_(i+1)−δ_i. Constants vanish and the nonconstant forbidden words project precisely to e_i−e_j for i≠j. There are q lifts per directed duad, and q−1 nonzero constants, giving the degree. A literal block-set replay examined 805 relative words at (q,m)=(3,2),(3,3),(3,4),(3,5),(4,3),(4,4),(5,3), giving degrees 8,20,38,62,27,51,34 respectively.

## Module bound and its equality

A compatible family can use at most one lift for each cyclic difference vector d in U={d:Σd_i=0}. Its translates by e_i are disjoint in the coset Σd_i=1, so the family size is at most q^(m−1)/m. Conversely choose m distinct sites v_i in the module (Z/q)^s, where s=ceil(log_q m). Impose Σd_i v_i=0; no directed duad survives, and the kernel has at least q^(m−1−s) vectors. Take one canonical lift per vector. When m=q^s the upper bound is achieved, without needing a field: the distinct labels are all module elements, so the syndrome map is onto using differences from the zero-labelled site.

## Correct, rather than just detect, one interval

Now q is an odd prime. Choose distinct address labels x_i in the field F_(q^s), and impose two syndromes

    Σ d_i x_i = 0,    Σ d_i x_i² = 0.

For a nonzero directed-duad error e_i−e_j the observed syndromes are u=x_i−x_j and v=x_i²−x_j². Thus u≠0 and the ordered addresses are (v/u+u)/2 and (v/u−u)/2. This identifies and removes the boundary error; the globally constant shift is ignored by differentiation, and the canonical lift of the corrected boundary recovers the transmitted order. The original error can be zero, in which case both syndromes vanish. The correction sphere has 1+m(m−1) elements in U. The code has at least q^(m−1−2s) elements, and at m=q^s this is exact: the vectors (x,x²) span the two-dimensional field space as a vector space over F_q. Indeed a vanishing linear form has form Tr(Ax+Bx²); polarizing in x,y forces Tr(2Bxy)=0, then B=0 and finally A=0. Since x=0 is included, the same span is available under the sum-zero constraint. This explains the near-perfect packing at those sizes.

## Archive transfers

[Snaky's mod-19 swap depth](https://github.com/eliottcassidy2000/math/commit/089d4a4353f942e709ca1a91d1a1fa185526388a) suggested separating the constant sheet drift from the registered swap. [Six factorization sheets and signed incidence](https://github.com/eliottcassidy2000/math/commit/0a904c7c690f5c37c0b299075a3774dffa55cd8b) suggested keeping the ordered pair of endpoints. [Multiplicative-three Hopf sheets](https://github.com/eliottcassidy2000/math/commit/e1cd4c6072db62a645ef6e3ba0bd4eb1aee50cfa) suggested keeping the product channel in addition to the linear readout, analogous here to the quadratic syndrome.
