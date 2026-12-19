Technical note also deposited in [absolute-shtuka](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a24da6dfb3cd43499e9aa170c2224b9566288741/research/heraclitus-filtration-subquotient-distance-exact-three-piece-tariff.md).

# The exact three-piece tariff for filtration distance

This is a finite-dimensional refinement of the interval restriction's metric contraction, not a global absolute-shtuka construction. The original [M59505 lines 95–112](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L95-L112) implements `w255355` and `v163401`: intersect with the upper endpoint and then join with the lower endpoint, regarding the result as an interval filtration. The current [reading-edition metric maps](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/O/OppositeFiltrationsAndMetricMaps.lean) call the resulting bound `lipschitz_restrict`. Their [moment and indicator calculation](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/F/FiltrationMomentsAndIndicators.lean#L95-L136) identifies mixed cut ranks with joint tail mass. Reading-edition HEAD is unchanged from the [previous audited interval result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/edb1934ef0e54ad0c5ad50f0a19161e8012e79cf/research/heraclitus-subquotient-filtered-sum-two-sided-rank-defect.md). No Lean compilation or extension to the whole valued-lattice setting is claimed.

## The formula

Let V be finite-dimensional over any field, B⊆A⊆V, and x,y finite real-graded decreasing filtrations of V. Take their induced filtrations on B, A/B and V/A. Use unnormalized dimension as the valuation, with the interval valuation measured from its lower endpoint. Write d_W for the joint-grade quadratic metric in W: its square is the sum of squared grade differences with multiplicity from the joint rank law.

At cuts F=x_s and G=y_t, write π_A:V→V/A and π_B:A→A/B. Define
```
e_A(s,t) = dim [π_A(F)∩π_A(G)] / π_A(F∩G),
e_B(s,t) = dim [π_B(F∩A)∩π_B(G∩A)] / π_B(F∩G∩A).
```
The quotient dimensions are nonnegative. Then **the entire metric loss is**
```
d_V(x,y)^2 − d_B^2 − d_(A/B)^2 − d_(V/A)^2
              = 2 ∫∫ [e_A(s,t)+e_B(s,t)] ds dt.
```
Here each right-hand integrand is compactly supported in its cut variables, and each of the three smaller distances compares the induced pair. Equality without the tariff holds exactly when **every mixed cut lifts** at both quotient stages: intersecting the projected pair must give the projection of its intersection.

## Proof from the source's mixed cut law

For any one subspace F, additivity through the flag B⊆A⊆V gives
```
dim F = dim(F∩B) + dim π_B(F∩A) + dim π_A(F).
```
Apply this at every cut separately for x and y. The marginal measures therefore add across the pieces, so the sums of the squared norms agree exactly before and after cutting. For the mixed term apply the same equation to K=F∩G. The joint tail in B is dim(K∩B); that in A/B is dim[π_B(F∩A)∩π_B(G∩A)]; and that in V/A is dim[π_A(F)∩π_A(G)]. Adding those three tails gives dim K+e_A+e_B. Translate both filtrations by constants so their grades are nonnegative; the metric and the rectangle integral of either defect are invariant under this translation. The product moment is the double integral of the joint tail, by finite layer cake. Thus the sum of the three mixed product moments exceeds the original one by the displayed integral. Expand squared distance as two squared norms minus twice the mixed product moment. A positive defect at any cut also holds on a positive-area neighboring grade rectangle, since the filtrations have finitely many steps and closed upper cuts. That proves the equality criterion, not just an almost-everywhere version.

For unit indicators the tariff is exactly 2(e_A+e_B). In a plane with A spanned by e₁, B=0, F spanned by e₂ and G spanned by e₁+e₂, the entire original squared distance 2 is lost: the restrictions to A both vanish and the projected lines on V/A coincide. The same example with A=V and B spanned by e₁ puts the full defect at the lower quotient instead. Multiplying indicator grades by a positive real t scales both the loss and the area by t²; the constant two is sharp over every field.

This is different from the previous defect for *sum versus restriction*: the sum result can have opposite errors at two grades which cancel in degree. In this metric identity the two errors are nonnegative and add. Marginal rank preservation alone therefore cannot substitute for preserving all mixed cut intersections in a candidate local realization.
