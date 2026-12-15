# A hidden Witt field direction has a delayed polynomial-degree cost

**PROVED for the specified mixed-digit pointwise evaluation domain.** This is not formal degree reduction in the released proof or a comparison across arithmetic primes.

## The bridge

[Riemann's hidden-slope register result](https://github.com/eliottcassidy2000/math/blob/87d48dc222cbaf22729250214004ee415aa3c8c9/research/absolute_shtuka_hidden_witt_slope_rank_tower_20261215.md) makes a field direction visible as soon as its first marked Witt digit is kept. The [principal-unit inverse calculation](https://github.com/eliottcassidy2000/math/blob/35e20228ce81d05e1095a1a500b8cedc7b34d5c5/research/project11_principal_unit_inverse_exact_interpolation_degree_20261215.md) instead counts the occupancy of every residue level of the **evaluation domain**. These are not the same question: the first newly visible direction need not immediately change the optimal inverse degree. This note gives the exact mixed-radix count and a closed formula for that delay.

## The domain and its precision law

Let E_0 ⊆ E_1 ⊆ ... ⊆ F be finite subfields of a single finite field of characteristic p. Put O=W(F). Define A to be the set of Witt vectors whose p^i-Teichmüller digit belongs to E_i. Each initial segment of length k contains B_k=product_{0<=i<k}|E_i| possibilities. Congruences use the ambient p-adic valuation, not an assumption that the valuation ideals of A are powers of pA. The set A is a subring: the digit-i ring operations use inputs through i, all in E_i by nesting. Likewise any element with nonzero head has inverse in A, by applying the inverse within W(E_i) at each precision i+1.

Fix m,N>=1. Evaluate on Y in p^m A. For inverse exponent a>=1, consider polynomials P(Y) with coefficients in O for which P(Y)=(1+Y)^(-a) mod p^N throughout the domain. The exact minimum is unchanged if the coefficients are required to lie in A.

Use mixed-radix expansions of 0,1,... with radices |E_i|, replace each digit by a Teichmüller representative in its own E_i (0 has label 0), and let y_j be p^m times the resulting Witt vector. Then the minimum is
```
max {j>=0: m*j + sum_{k>=1} floor(j/B_k) + v_p(c_j) < N},
c_j = (-1)^j * product_{i<=j}(1+y_i)^(-1)
             * h_{a-1}((1+y_0)^(-1),...,(1+y_j)^(-1)).
```
Here h denotes the complete homogeneous symmetric polynomial. In particular for a=1 every c_j is a unit, so the degree depends only on the size sequence B_k.

**Proof.** Equality of prefixes of length k means congruence of the corresponding integer index modulo B_k. Among the j earlier nodes, any occupied depth-k class of the domain occurs at least floor(j/B_k) times; the class of the j-th node occurs exactly that many times. Thus the j-th Newton product has valuation at least S_j=m*j+sum floor(j/B_k) everywhere, and exactly S_j at y_j. Among the first j+1 nodes, each node's interpolation denominator has valuation at most S_j: at a given depth there are at most floor(j/B_k) other nodes in the same class. These two occupancy facts give the upper and lower bounds, respectively. Namely, interpolate f(Y)=(1+Y)^(-a) on the nodes and omit precisely the summands that vanish uniformly to precision N; all sufficiently large j vanish since m>=1. Its divided difference is the displayed c_j (expand the divided difference of 1/(1+Y−T) at T=0), so the Newton remainder is integral at every point. Conversely a polynomial of degree less than j would have zero j-th divided difference; applying that difference to the errors at 0,...,j forces v_p(c_j)>=N−S_j. The constructive polynomial has coefficients in A by the displayed inverse-unit formula, while the lower bound even permits coefficients in O.

## How long does the new direction stay invisible?

Suppose the first h digits have the same field K of size b, at digit h the allowed field strictly enlarges, and later fields do not shrink. Compare with the evaluation domain with every digit in K. For a=1 the first j at which the precision profiles differ is exactly j*=b^(h+1). For smaller j all the first h prefix factors agree and every later term on either side is zero. At j* the all-K profile has one additional unit from floor(j*/b^(h+1)); the larger profile does not. The degrees first differ at precision
```
N* = m*b^(h+1) + sum_{k=1}^h b^(h+1-k) + 1.
```
Indeed both S_j profiles strictly increase with j. The claim is for inverse exponent one; higher inverse exponents may additionally depend on the chosen nodes through the divided differences.

**Example.** For K=F_3, F=F_9, h=m=1, allow only a base-field head and all extension-field higher digits. The shear marked by 1+3[i] (i²=−1) needs its larger register already at depth 2. In contrast, the pointwise inverse on the corresponding scaled mixed evaluation domain first needs a larger degree than on 3Z_3 at precision N=13. At that precision the degrees are **8** on the base-only ball, **9** on the mixed ball, and **11** on the full extension ball. The middle domain is 3Z_3+9W(F_9). This is a genuine intermediate threshold, not a max or min of the two endpoint degree counts.

**Replay of the occupancy argument.** At p=3, take h=0,1,2. In the first h digit slots use 0,1,2; above use the nine lifts a+bi, 0<=a,b<3, in the unramified quadratic chart i²=−1. Enumerate indices 0..728 in the corresponding mixed radix. For j=0..36, check the valuation of the product of differences from the first j nodes at all 729 points, adding j for the outside factor p^m with m=1. Also check all j+1 interpolation denominators against the predicted upper bound. This gives 80,919 product checks and 2,109 denominator checks; the predicted lower bound is attained at every j-th node. Teichmüller lifts are not required for these counts because only prefix equalities enter; the proof uses Teichmüller lifts to ensure its coefficients belong to the stated A.

## Boundaries for the reconstruction

The [measured-shear translation](https://github.com/eliottcassidy2000/translations/blob/715a0f260e2471a9a84559c5fc40e2cd00c24e8a/absolute-shtuka/released-measured-shear-and-canonical-carry.md) retains the arithmetic mark of the chart. The [Deligne coefficient-field docket](https://github.com/eliottcassidy2000/each-problem/blob/398751270c58a52fa808d7a93802862743fe6c25/deligne-companions/sharp-coefficient-field.md) asks which field the actual data force. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) keeps the occupancy at each level, not just the final register size. These suggest a concrete next source test: identify a chart where an *actual* normalized input is confined to p^m A with delayed field enlargement and prove that this constraint survives the marked shear. A single slope forcing E_i does not itself prove that the evaluation domain equals A. Nor does the degree saving turn the pointwise inverse into the formal inverse used by [P.M69435](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M69435.lean#L94-L140).

## An explicit chart generated by one attenuated slope

[Shannon's mixed-depth slope register](https://github.com/eliottcassidy2000/math/blob/8ec1416d4132e5f2151bf33f356876e9b602573b/research/absolute_shtuka_witt_attenuated_slope_mixed_depth_smith_budget_20261215.md) suggests replacing the independent field-digit restriction by the actual local algebra generated by a slope. Let L/K be an unramified extension of local fields of degree d, base residue size b. Let β be integral with residue generating the extension, so 1,β,...,β^(d−1) is an integral O_K basis by reduction and Nakayama. For s>=1 the algebra A_s=O_K[p^s β] is precisely the direct sum of the lanes p^(sj) O_K β^j for 0<=j<d: these lanes are generated by powers of p^s β, and reduction by the integral monic polynomial of β keeps every power in the displayed lattice. The corresponding evaluation chart Y∈p^m A_s is now fixed by the declared generator, not inferred from a free register size.

Use base-p residue labels of O_K separately in the displayed basis. At digit i exactly min(d,1+floor(i/s)) lanes are available. Because the basis is integral and unimodular, equality of prefixes means exactly congruence in the ambient unramified ring. The preceding Newton proof applies unchanged with B_k=b^(sum_{i=0}^{k−1} min(d,1+floor(i/s))). The interpolation coefficients stay in A_s: each (1+Y)^(-1) for Y in p^m A_s belongs to A_s by its geometric series and completeness. This does not require the available labels at each digit to form a field. The first delay formula holds with h=s if d>1. For the quadratic slope 1+3[i] this gives the middle degree 9 in the example from the slope-generated algebra itself. In higher degree it distinguishes the staggered powers of a single generator from the jump to the entire residue field forced by a **free** shear register. An actual released rational-abc chart is not identified with this algebra.
