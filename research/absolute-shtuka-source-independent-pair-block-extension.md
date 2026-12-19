# Append a whole overlapping pair across a disjoint source support

This extends the [independent-column identity](absolute-shtuka-source-disjoint-column-bernoulli-extension.md): internally overlapping paths can be appended **two at a time** provided that their union of supports is disjoint from the old block. The proof uses the stronger source map–intersection identity, not just scalar pair moments. It is a paper derivation from the pinned lemmas, not a new Lean build.

At given thresholds let U,V be the two added steps, with dimensions u,v and c=d(U∩V), scalar mass normalized to 1. Let S be the old column join. Write R_00,R_10,R_01,R_11 for the four ranks after including neither added full column, just the first, just the second, or both. Then the actual joint threshold rank is exactly
```
(1−u−v+c) R_00 + (u−c) R_10 + (v−c) R_01 + c R_11.
```
Thus the two added scores retain their actual bivariate law and are jointly independent of the old common-layer law, if one exists. In particular any finite system decomposing into disjoint-support blocks of size at most two has one common law for all rational coefficient matrices, even when its supports overlap inside each pair.

## The key fiber identity

If the new columns are linearly independent, pull S back along their two-column map to the old-generated subobject A of the two-coordinate module. Write A_x,A_y for its intersections with the two axes, C=U∩V, and use superscript 2 for rectangular powers. The claim is
```
A ∩ (U × V)
  = (A ∩ C²) + (A_x ∩ U²) + (A_y ∩ V²).
```
Here are the two source steps. [w246876](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M69452.lean#L142-L152), with closure and disjointness, gives d(A∩T²)=d(A)d(T) for T=U,V,C,U+V. Modularity then gives equality of ranks on the inclusion
```
(A∩U²)+(A∩V²) ⊆ A∩(U+V)².
```
Faithfulness upgrades it to equality (the source uses w481802 for this step in its map–intersection argument). So split a member of A∩(U×V) as a+b with a in A∩U², b in A∩V². The second coordinate of a and first of b both lie in C. By applying the [source map–intersection argument w639178](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M69452.lean#L150-L165) to the respective coordinate projections, each can be lifted back into A∩C². Subtract those lifts to put the two remaining pieces on the named axes. This proves the identity without choosing complements.

The x-axis piece intersects the first summand in A_x∩C². Adding the y-axis piece gives overlap A_y∩C²: a vector in it whose first coordinate vanishes must have had the x-axis contribution inside C² already. Consequently the dimension of the fiber above is
```
c·d(A) + (u−c)·d(A_x) + (v−c)·d(A_y).
```
Match the three terms to the intersections of S with both full columns or with each full column separately. Adding the dimension of the new-column join, and subtracting the fiber dimension, gives the four-state formula. If both columns are nonzero parallel, replace the pair by one threshold subobject U+V and use the earlier independent-column identity; zeros can be ignored. This exhausts the possibilities.

All four on/off ranks on a realized old block are read without changing its sampled scores: quotient the old coefficient columns by the span of the included full columns and add the dimension of that span. Finally the two-threshold intersection law on U,V is a genuine bivariate law by modularity, as in the independent-column note. This establishes the simultaneous law on any finite threshold grid; the probability-model version uses the filtration's endpoint/continuity properties.

The remaining problem is a support-connected core of three or more paths. No disjoint-product step can cut such a core into blocks.
