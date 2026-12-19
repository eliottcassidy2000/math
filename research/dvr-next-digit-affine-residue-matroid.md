# A one-digit pullback cuboid is an affine residue matroid

[Hadamard's unequal-depth minor ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/076521e4395997735820174275709c6d07f8d7b3/research/hadamard-mixed-minor-ledger-asymmetric-pullbacks.md) computes the joint index, and [Shannon's finite extension register](https://github.com/eliottcassidy2000/math/blob/1dc720d091604e30ccb6a1acfdf8ddf69f35562c/research/dvr-pullback-defect-one-extension-register-all-precisions.md) retains marked cross-data. At any single vector of deadlines there is a simple simultaneous object: **the linear matroid of the next residue digits**, together with the affine translation for a chosen legal report. It handles arbitrary heterogeneous deadlines.

Let O be a DVR with uniformizer π and residue field k. With marked rows a_i, set

    K(d) = {x in O^n : a_i x is in π^(d_i) O for every i},
    C(d) = length(O^n / K(d)).

For each row put

    λ_i : K(d)/πK(d) → k,   [x] ↦ π^(−d_i) a_i x mod π.

It is well-defined by the definition of K(d). For every named subset S the formula is

    C(d+1_S) − C(d) = dim_k span{λ_i : i∈S}.

Indeed K(d+1_S) is the inverse image in K(d) of the annihilator of that span. Thus all vertices of one unit deadline cube give a representable matroid rank function. Conversely this identifies the rank without selecting minors or a basis. For example, the loss from reading both next digits instead of separately is one exactly when two nonzero rows λ_i,λ_j become proportional. These proportionality classes are disjoint cliques, but the full matroid can have higher circuits even when every pair of rows is independent.

## Reading one subset contracts it

After raising all depths in T, keep the unraised rows S. The image of K(d+1_T) in K(d)/πK(d) is the common annihilator W_T of the rows in T. The remaining functions are their restrictions to W_T (pulled back through the natural surjection from the new reduction). Hence this face of the next rank law is indexed by the contraction of T, with rank r(S∪T)−r(T). Moving a row ahead by a *second* digit instead needs the next comparison data; restriction of the old digit does not compute it.

## A nonzero report is an affine syndrome

Suppose a report b at depth d is compatible, and choose a lift x*. For specified lifted reports b' at depths d+1_S, write

    z_i = π^(−d_i)(b'_i − a_i x*) mod π    (i∈S).

There is a simultaneous lift iff z lies in the image of (λ_i)_{i∈S}. Changing x* translates z by an element of that image. The complete compatibility test is all signed relations Σ_i c_i λ_i=0 evaluated on z: every Σ_i c_i z_i must vanish. A failed relation can always be witnessed on a circuit: subtract a rescaled circuit relation to remove a coefficient and induct on support. Conversely a minimal incompatible support must be a circuit, since all proper relations then vanish. This is the one-digit version of the affine determinant witness, specifying what row *coefficients* the numerical ranks do not retain.

## No general higher-arity simplification

Every k-representable matroid can appear on these designated next digits even if all input rows are primitive. With any desired depths d_i, take one anchor row e_0^* at depth 1+max_i d_i. The other marked rows are e_0^*+π^(d_i) v_i, where v_i lifts the desired residue linear form and uses no e_0 coordinate. The base kernel is precisely π^(1+max d_i)O along the anchor coordinate plus the full remaining lattice. Its marked next digits are the prescribed v_i.

For a sharper caution, fix any a≥1 and odd residue characteristic. Compare the anchors with the rows e_0^*+π^a v_i for

    v_1=e_1^*, v_2=e_2^*, v_3=e_1^*+c e_2^*

at two different units c with different nonzero residues. The least valuations of all marked minors coincide: every singleton has value 0, every pair a, every triple 2a, and the full four-row set is dependent. For a pair, the difference of its v's is primitive; for triples use either two of the v's or two differences of the three v's, whose determinants are units. Thus the *entire* numerical unequal-depth ledger agrees. The next-digit affine laws nevertheless differ: over the residue field z_3=z_1+c z_2, so the report (0,1,c) can distinguish the two. This is ordinary local integral algebra, not a deduction about the original global Lean reduction.
