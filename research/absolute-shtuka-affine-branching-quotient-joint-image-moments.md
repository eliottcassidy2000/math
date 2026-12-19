# Branching quotient moments use a joint image, not branchwise denominators

In the [quotient-chain law](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md), a column is tested at its earliest stage. For a branching diagram it may have several incomparable earliest stages. Multiplying the marginal denominators would count the same column randomness twice. There is an exact replacement retaining the complete branch diagram.

Let M be a finite module over a DVR. Independently draw v_j uniformly in c_j+π^(b_j)M. Index a finite family of observed subsets S of the named columns by a poset P, with S(x)⊆S(y) whenever x≤y, and include a common root 0 with S(0)=∅. Use the quotient diagram Q_x=M/<v_j:j∈S(x)> with its arrows. A test diagram T on P has surjective arrows; write τ_x:T_0↠T_x for the root maps. Require the diagram to commute. For each j let A_j be the minimal observed nodes whose subset contains j. Define

    D_j:T_0 → ⊕_(x∈A_j) T_x,  t ↦ (τ_x(t))_x,
    H_j = image(D_j).

The exact expected number of componentwise surjective maps of diagrams Q→T is

    #{ f:M↠T_0 : D_j f(c_j) ∈ π^(b_j) H_j for every j }
    / ∏_j |π^(b_j) H_j|.

Indeed naturality forces every map to be induced by f. Killing column j on all branches is equivalent to killing it on A_j. Since f is onto, D_j f takes its uniform affine coset to a uniform coset of π^(b_j) H_j; its simultaneous zero probability is either zero or the inverse order of this subgroup. Independence is between named columns, not between appearances of the same column. If A_j is empty then H_j=0, with order one. For chains each H_j is just that one earliest target.

Count the numerator by the same residue-subspace Möbius inversion at T_0 as in the chain case. For an inverse image of a residue subspace U⊂T_0/πT_0, the linear tests still have codomain H_j/π^(b_j)H_j, independent of U. Invert by total diagram length: a componentwise surjective map can preserve total length only if every component is an isomorphism, and then the natural transformation is an isomorphism. This gives the entire branching diagram law, not only marginal lengths, without tracking the random branches online.

### Smallest branch check

Take T_0=M=F_q² and two labelled leaves with target F_q. For one uniform column used in both leaves, if both root maps project to the first coordinate, its simultaneous zero probability (for each fixed onto f) is 1/q, not 1/q². For the two coordinate projections the probability is 1/q². The two test diagrams have identical node types but are not isomorphic, since the two kernels coincide in the first and differ in the second. With depth one and center e₂, the first test with f=id passes and the second fails deterministically. Thus both the common random draw and the named center need the joint map.

This is a finite linear quotient calculation, not arithmetic Frobenius gluing. Its joint-image rule is the branching version of the [single-target affine moments](./absolute-shtuka-affine-repair-quotient-surjection-moments.md).
