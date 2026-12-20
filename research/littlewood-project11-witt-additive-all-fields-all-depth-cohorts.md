# Additive weighted Witt packing at non-prime subfields and unequal depths

Let q=p^f, Q=q^e. Give lane i depth d_i and digit weights p^j w_i, where w_i>0. An **arbitrary additive** point retraction maps the product of W_(d_i)(F_Q) to its named W_(d_i)(F_q) subspace. No F_q-linearity assumption is required. For each fixed depth d, sort that cohort's weights v_1≤…≤v_k and set
```
F_0=0,
F_i=min_(1≤r≤min(i,e)) (F_(i-r)+(Q−q^(e−r))v_i).
```
The sharp strict source cutoff for the full finite target function space is
```
1 + Σ_d (1+p+…+p^(d−1)) F_{m_d}.
```
This simultaneously strengthens the [linear weighted grouping law](https://github.com/eliottcassidy2000/math/blob/ccda8e204cf345ab472b9856fbda273d612b0fa9/research/littlewood-project11-witt-weighted-packing-all-lanes.md), the parallel [prime-field additive theorem](https://github.com/eliottcassidy2000/math/blob/e989de2bbcbefe4735fce27b1959181a757ec1f6/research/project11-weighted-prime-field-witt-contiguous-blocks.md), and the [unweighted mixed-depth law](https://github.com/eliottcassidy2000/math/blob/56d5980132e75d11756a7fc83b83209c6ee63a7f/research/littlewood-project11-witt-packed-unequal-depths.md). It remains a finite point statement, not Frobenius-equivariant in general.

## 1. Fractional ranks cannot improve the depth-one bound

Split each target F_q coordinate into f named F_p components. An additive retraction is F_p-linear and has p-linearized coordinate polynomials with an ef-element Frobenius orbit of columns per source lane. Use the conjugate-column basis argument from the linear grouping proof, now over all p-powers and with f times as many target rows. Evaluation of a full source orbit on its embedded F_q basis gives all f named standard coordinate vectors, since the map is a retraction. Therefore, scanning lanes from heaviest to lightest, the accumulated rank after i lanes is at least f i.

Let r_i be the rank increment of lane i. In the Frobenius-stable quotient by earlier lanes the highest r_i consecutive p-power columns are independent. Their kernel-indicator basis witness has ordinary digit cost Q−p^(ef−r_i) in this lane: selecting each column p−1 times gives that cost and the noncancelling determinant-to-the-(p−1) coefficient. This witness does not require r_i to be divisible by f. Write y_i=r_i/f. The witness lower bound is exactly
```
Σ_i w_i [Q−q^(e−y_i)],
0≤y_i≤e,    Σ_(j≤i)y_j≥i,    Σ_i y_i=m.
```
Minimize this concave function over the full indicated polytope. A minimum occurs at a vertex, and every vertex has integral y_i. Indeed put S_i=Σ_(j≤i)y_j. The inequalities become S_i≥i and 0≤S_i−S_(i−1)≤e, with endpoints S_0=0 and S_m=m. Form the graph of tight neighboring difference constraints. At a vertex each connected component must contain an anchored S_i (a tight lower bound or a fixed endpoint), or else its coordinates can move together a little in either direction. Anchors and tight differences are all integer, proving integrality.

At integer increments, allocate each zero lane to a prior lane's excess y_i−1, as permitted by the prefix constraints. The result is a partition into groups of size at most e, head the heaviest in each group. Its cost matches the expression exactly. Sorting groups by heaviest weight and recutting the sorted lanes into consecutive blocks of the same sizes can only reduce maxima. This gives precisely the stated recurrence and lower bound, even for an additive map in which actual rank increments split subfield coordinates fractionally. Conversely separated optimal blocks use the F_q-linear packing, so the lower bound is sharp.

## 2. Weighted kernel coefficient extraction by digit and depth cohort

Order blocks first by native digit j, then by decreasing full lane length d. Additivity preserves the p-power filtration. A map from length s to length d>s has image in p^(d−s), by the annihilator of p^s in length d. Thus a shorter lane cannot affect the same digit of a longer lane. At the current block, the corresponding layer equation is affine in its own inputs with a fixed additive linear part (the same-cohort map on that associated graded). Its linear part is onto and restricts to the identity on the named target block. Prior zero equations depend only on earlier blocks.

Every partial input satisfying the preceding zero equations can be extended to the full kernel: solve all later block equations sequentially, using the surjective diagonal map at each step. At any preceding tuple the allowed present block is consequently empty or a translate of a fixed same-cohort additive kernel, and the latter occurs **everywhere** in the projection of the kernel onto the preceding blocks. This is stronger than a bound on the cardinality of the slice.

Now start from the full zero-fiber indicator and eliminate blocks backwards. For a nonempty slice choose any monomial of maximal *weighted* degree of the fixed diagonal kernel indicator. Translating inputs cannot change its coefficient, because a different monomial capable of contributing must be componentwise at least as large and, if different, would have strictly larger weighted degree. The extracted coefficient function is thus a nonzero constant times the whole projected indicator. The depth-one bound just proved makes that monomial cost at least p^j F_{m_d}. Repeated extraction accumulates these bounds in a **single** monomial. Independent optimal packings on equal-depth cohorts realize the upper bound, completing sharpness.

For example, take F4 inside F16, coexisting depth-one and depth-two lanes, with two weights (1,2) at depth one and a weight 3 at depth two. The first cohort has exact degree min(12·1+12·2,15·2)=30. The second costs 12·3(1+2)=108. The exact strict cutoff is 139, even allowing arbitrary additive mixing of the two prime-field coordinates in every F4-valued mark. Full linear point registers and finite alias/reduction statements should not be identified with an integral descent construction.
