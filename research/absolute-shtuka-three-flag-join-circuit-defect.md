# Three flags: a rank-one join and a triangle circuit detect the same defect

**Exact finite-dimensional sector of the pinned join-of-columns formula**, not an assertion about existence of the source's object. Let W be a nonzero finite-dimensional rational vector space and d=dim/dim W. Take three finite decreasing threshold flags, each running from W to 0. Denote their three subspaces at chosen thresholds by U,V,T. Consider the two particular integral matrices
```
J = [1 1 1]
C = [1 0 1; 0 1 1].
```
The measured rank is the dimension, normalized by dim W, of the join of the images of the three threshold subspaces in W^rows. This is the ordinary version of [w104239](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L22-L32).

Write the nonnegative distributivity defect as
```
δ = d((U+V)∩T) − d((U∩T)+(V∩T)).
```
Both matrices individually look like small pieces of the common-layer dictionary. Together they admit one common joint threshold-score law for all thresholds precisely when δ vanishes at every threshold triple, if the one- and two-column ranks are also retained.

## How the two matrices argue

One- and two-column probes fix the individual and pair occupancy probabilities at each threshold: they are the corresponding subspace and intersection dimensions. The triangle circuit C measures d(U)+d(V)+d(T)−d(U∩V∩T): the kernel of (u,v,t)↦(u+t,v+t) consists of (−t,−t,t) with t in the triple intersection. Its Boolean sampled rank is the number of active columns minus the all-three-active indicator. Thus C fixes that indicator's mean to d(U∩V∩T).

By the dimension identity for two sums, J instead measures the ordinary inclusion-exclusion expression with the triple term d(U∩V∩T)−δ. Its sampled rank is the logical OR, so with the same one- and two-column probabilities it would force *that* value for the all-three-active probability. Their difference is δ. For example, the rational lines spanned by (1,0),(0,1),(1,1) have join prediction −1/2 versus circuit prediction 0. This example isolates the obstruction, not a counterexample to the full Gaussian or arithmetic axioms.

## Why vanishing suffices for whole finite flags

The triple *intersection* dimensions always define a probability law on the common threshold grid for three finite flags. To see positivity, for a candidate atom let S be the intersection at its three looser bounds. Inside S let A,B,D mean tightening one of the three bounds, respectively. The candidate atom is the alternating dimension sum
```
d(S)−d(A)−d(B)−d(D)+d(A∩B)+d(A∩D)+d(B∩D)−d(A∩B∩D)
= d(S)−d(A+B+D)+δ(A,B,D) ≥ 0.
```
These atoms telescope to 1 and recover all triple intersection dimensions. Hence this law works simultaneously across scales for C and the unary/pair probes. It also works for J exactly when its δ vanishes everywhere. The argument on any finite threshold grid is compatible with refinement. Passage to a real continuous law needs the usual continuity and limiting endpoints, not just finite additivity.

For any fixed rational column matrix with three columns, the same common law then works: rank 3 on the independent support gives a sum of unary dimensions; rank 2 with all pairs independent gives C after changing basis and scaling columns by nonzero scalars, or else splits as a parallel pair and an independent column (ignoring zeros); rank 1 is J on the nonzero columns. These exhaust the matroids on three columns.

**Distinction from the quota inversion:** the [Crapo inverse](absolute-shtuka-marked-matroid-quota-inverts-joint-law.md) tests whether one fixed matroid's shift functional can come from a comparison law. The present test asks whether two different fixed matrices on *the same three named flags* can share it. A proof that both pass separately does not establish that their laws agree. The missing arithmetic step is to determine whether the source axioms force the corresponding mixed distributivity defect to vanish on the relevant admissible paths.
