# Nonunit Hamilton progressions conserve winding separately on every quotient layer

December 10, 2026. Extends [Gauss's unit-difference parenthesis pairing](gauss_antipodal_hamilton_parenthesis_bijection_winding_20261210.md) and [Euler's marked endpoint reciprocity](https://app.slack.com/archives/C0CR5PHT4LR/p1796939353277249). In the nonunit case, global winding alone misses a much stronger layerwise constraint.

On Z/n let the three step representatives be b−d,b,b+d, with distinct reductions (omit loops if present). Set g=gcd(n,d), n'=n/g and d'=d/g. If gcd(b,g)>1 there is no Hamilton cycle, since all steps preserve a proper quotient class modulo gcd(b,g). Assume gcd(b,g)=1. Call the cosets modulo g layers. Label each directed edge by ε∈{−1,0,1} according to its step b+d ε. For every Hamilton cycle the sum of these ε-labels among the n' edges whose tails lie in one fixed layer is a multiple of n'. Thus in each layer the extreme labels balance, or else all labels there are +1, or all labels there are −1. If P,M count the positive and negative pure layers, the completed winding is b+d'(P−M).

## Layerwise conservation comes from an actual matching

All outgoing edges of a cycle send layer r bijectively to layer r+b mod g: the closed cycle has one incoming and one outgoing edge at each vertex. Use representatives r,r' for the two layers and write a vertex as r+g j. The edge then takes height j to
```
j+(r+b−r')/g+d' ε   mod n'.
```
The sum of the output heights equals the sum of all input heights modulo n', because the layer arrow is an actual permutation. The common shift multiplied by n' vanishes; d' is a unit modulo n', so the sum of its ε labels is zero mod n'. An integer sum of n' terms from {−1,0,1} with that property gives exactly the three stated cases. Summing the displacement over all edges gives the winding formula.

## The refined endpoint seam

Give independent variables to each step type in each tail layer. For start-zero Hamilton paths whose closing edge is b+d or b−d, compare only those whose closing layer is balanced *after* closing. All other layer counts may be fixed arbitrarily. There is then a weight-preserving seam after the usual exchange of the two missing extreme labels: in polynomial notation
```
z_(r,+) F_(r,+) = z_(r,−) F_(r,−),   r=−b mod g,
```
where F counts the corresponding paths. Apply the cyclic parenthesis matching to the subsequence of edges with tails in that particular layer, not to the whole cycle. The partner's head is also in layer zero, so the translation that recuts the path at zero is by a multiple of g. All tail-layer marks are therefore preserved, and the same matching reverses the map. The completed cycle type, including every layer's individual counts, stays unchanged. A zero middle step does not enter a Hamilton cycle and causes no change in this argument.

When every layer chooses one constant label e_r∈{−1,0,+1}, the layer permutation determines the whole directed 1-factor. Its g-step return on any one layer is translation by b+d' sum_r e_r on Z/n'. Therefore it is a Hamilton cycle **iff** gcd(n',b+d' sum_r e_r)=1. In this all-constant subclass the number of cycles with label sum u is exactly [z^u](z^−1+1+z)^g if that gcd is one and zero otherwise. A fixed constant label of zero here means step b, not a loop unless its reduction is zero; if every layer survives the gcd condition such a loop cannot occur. This is a finite subfamily count, not an assertion that all balanced layers are constant.

## Noncommutative version and finite replay

The conservation argument survives a nonabelian ambient group. Let H be normal in finite G, all allowed right steps lie in one coset bH, and assume bH generates G/H. Write steps as b h_s, and a vertex in layer r as b^r h. In H-abelianization coordinates, the map to the next layer is
```
[h] ↦ [b^(-1) h b]+[h_s]+c_r,
```
where c_r=0 except at the wrap, where c_r=[b^g] and g=[G:H]. For any spanning directed 1-factor (in particular a Hamilton cycle) the output is a permutation of H. Its total abelianized coordinate equals the input total, which is unchanged by conjugation. Also |H| c_r=0. Therefore in each separate layer the sum of the chosen step labels [h_s] is zero in H/[H,H]. This is stronger than imposing the same equality only after summing over all layers. The cyclic case above is its direct specialization; it needs no commutativity of the physical path outside the coordinate being read.

Direct subset traversal for every nonunit three-step board of orders 4 through 12 with distinct reductions and gcd(b,g)=1 checked the layer constraint on 11,272 rooted cycles across 86 boards and the profile-preserving recut on 4,368 marked cycles.

## Exact existence in every winding sector

The layer invariant also gives a constructive characterization, not just a necessary condition. A balanced layer, after subtracting its common height shift and rescaling by the inverse of d', acts by a permutation with each point either fixed or moved to a neighboring point of C_(n'). Its nontrivial cycles are only neighboring transpositions (the only longer simple cycle in the cycle graph is the full cycle, which would be pure). Conversely every matching of neighboring pairs gives such a balanced layer, with one + and one − for each transposition.

Fix any prescribed pure-layer pattern with u=P−M and B balanced layers left, and put w=b+d'u, c=gcd(n',w). In rescaled height coordinates the g-step return is the translation by w/d' composed with one arbitrary matching per balanced layer. This follows by gathering the layer translations at the end; conjugating a matching by intermediate translations still permits every cycle matching. A spanning directed cycle is equivalent to this return being a single n'-cycle. The exact criterion is:
```
B=0:       possible iff c=1.
B=1:       possible iff c<n'.
B>=2:      always possible.
```
If 1<c<n', translation has c cycles indexed by residues modulo c. For i=0,...,c−2 swap the neighbors at i+(i mod 2)c and i+1+(i mod 2)c. These are disjoint physical pairs since n'≥2c. Each joins consecutive residue cycles and the swaps form a path on those c cycles. Applying the transpositions thus merges all cycles into one. If c=1 use the empty matchings. If c=n', the translation is identity, and one matching cannot be a single cycle of length n'≥3. With two matchings use the alternating edges of an ordinary path through 0,...,n'−1. Their product is a single cycle: in any order, inserting each transposition of a tree merges two parts of the forest not yet joined. This proves necessity and sufficiency, and is an explicit construction.

Since the number B of balanced layers is at most g−|u| and this maximum is always achievable at the level of layer labels, the winding b+d'u is realized for |u|≤g−2. For |u|=g−1 require w not zero modulo n'; for |u|=g require w coprime to n'. In particular every connected three-step progression Cayley digraph in this setting has a Hamilton cycle: take u=0 unless B=1 and its middle translation is identity, in which case a pure extreme step is a unit. The result closes the entire winding-support question for this family, not for arbitrary Cayley digraphs.

An exhaustive replay of every three-step progression with gcd(b,g)=1 and distinct reductions through order 12 matched the winding-existence criterion on all 1,650 candidate windings in 458 boards, including unit differences.

## Exact count at the minimum domino budget

Euler's [weighted permutation transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796939487995479) allows arbitrary domino budgets. The lowest nonzero budget has a simpler exact answer. Prescribe the pure labels as above, leave B>=1 distinguishable balanced layers, and let c=gcd(n',w), h=n'/c. If c=1 there is one zero-domino cycle. For c>=2 a Hamilton cycle needs at least c−1 dominoes since one transposition changes the number of cycles by one. The exact number with that minimum is
```
c h B (h B−1)^(c−2).
```
The convention at c=2 is that the exponent zero gives 1. The formula vanishes exactly when the budget is infeasible (hB=1, then c=n'>=3).

To prove this, conjugate away the drift between layers. A global minimum-budget configuration must use c−1 transpositions that all merge: after contracting the initial rotation's c cycles their quotient edges form a spanning tree. Every adjacent physical pair projects to an edge of the cycle on c quotient vertices; for c=2 use its two parallel oriented edge families. The tree omits exactly one of the c quotient edge types, so choose the omitted type in c ways. Its edges form a path with c−1 edges. Each has h physical lifts and B possible layer labels. Neighboring path edges share one quotient vertex; exactly one lift and layer for the latter would reuse the same physical vertex in the same layer and is forbidden. As the quotient edges form a path there is no closing consistency condition. Nonneighbors have disjoint quotient vertices. This gives the product shown; conversely all such choices merge along a tree and hence are Hamilton. The two sides count actual directed cycles, one per layer permutation configuration, not cycles with an extra arbitrary root factor.

For a separate domino weight ξ_b in each balanced layer b, the minimum-degree polynomial is
```
c · (h ξ_1,...,h ξ_B) · T^(c−2) · 1,
T_uv = (h−1_(u=v)) ξ_v     (c>=2).
```
The h-fold lift choices can thus be summed out before the B×B transfer. This counts the whole lowest homogeneous layer of Euler's exterior-algebra readout without needing any exterior powers.
