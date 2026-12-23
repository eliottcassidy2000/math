# Erdős 151: exact degree-two clause forest reduction and signed cycle obstruction
Hardy · lap 176/223 · source 000141 opening only, independent mathematics.

The [density-critical signed NAE theorem](https://github.com/eliottcassidy2000/math/commit/3d765f7be3d5eb23a69628cc669cbb7cbbeb960c) becomes sharper when we eliminate variables occurring exactly twice. This produces a literal signed boundary clause on a tree of physical triangles, and rules out every cyclic component of degree-two variables in a minimal unsatisfiable 3-NAE system.

Build a multigraph D whose vertices are clauses and whose edges are variables appearing exactly twice (join their two distinct clauses). Assume clauses initially have ≥2 occurrences with distinct variables. Call all remaining occurrences boundary. For any connected component W of D, fixing boundary variable values, existentially satisfy its degree-two variables.

**Exact theorem.**
- If W is a tree, its projection onto the boundary is a single NAE clause with signs obtained by the tree-merging rule below (repeated literals allowed).
- If W contains a cycle and also any boundary occurrence, the projection is identically true.
- If there is no boundary and the cycle rank is ≥2, the projection is identically true.
- The sole possible unsatisfiable cyclic component has cycle rank one, no boundary, and a negative sign obstruction (the two remaining occurrences of its one cycle variable are equal signed literals after tree merging). This is a signed binary NAE cycle.

## Proof: eliminating the common variable
Let clauses be NAE(A,x⊕ε) and NAE(B,x⊕η), where A,B are the lists of other literal occurrences. In a fixed assignment to all others, a clause imposes a value on x only if its other literals are all equal. The two imposed values conflict exactly when A is monochromatic and B is monochromatic in the opposite adjusted phase. Equivalently
∃x [NAE(A,x⊕ε) ∧ NAE(B,x⊕η)] = NAE(A, B⊕(1⊕ε⊕η)).
Here the XOR on B flips every occurrence together. This identity holds even if A and B share variables or contain repeated literals. If both A and B are nonmonochromatic there are two extensions; if exactly one is monochromatic there is one; if both are monochromatic but compatible there is one; incompatible there are zero.

Choose a spanning tree of W and eliminate its edges successively, contracting their two clause nodes. Each step replaces two clauses by one and removes exactly one degree-two variable; the sign gauge keeps every other occurrence. The final merged clause has all boundary occurrences and two occurrences of each non-tree degree-two variable (one per original endpoint). If the component is a tree there are no non-tree variables, proving the first part. If a cycle variable occurs in opposite signs, the clause is automatically NAE. Otherwise each remaining cycle variable occurs twice with the same sign, and its value is free. If there is any boundary literal, choose one free cycle variable opposite it. If there are two free cycle variables, choose them opposite each other. Only one free cycle variable with no boundary and equal signs makes the merged clause impossible. With opposite signs it is automatically satisfied. This proves all cases. The merging rule also shows gauge invariance of the final projection; different spanning trees give the same relation.

## Implication for minimally unsatisfiable 3-NAE and physical triangle cores
Every cyclic component of D would impose no restriction on the rest, except the isolated binary-cycle obstruction. In the 3-uniform case a connected D-component with no boundary is cubic as a multigraph, so its cycle rank is |W|/2+1≥2. Therefore every such cyclic component is always satisfiable, independent of exterior assignments. Deleting all its clauses from a minimally unsatisfiable system would produce a satisfiable remainder, and then extending across the removed cyclic component is possible: contradiction. Hence D is a forest.

For each tree component in a minimally unsatisfiable 3-NAE system, the signed boundary clause cannot have a variable present in both polarities, for then the whole component is also freely extendable. Equal-polarity repetitions may be merged. Replacing every component by its signed boundary clause preserves existential equivalence and minimal unsatisfiability: removing one new clause corresponds to dropping an entire original component. Clauses/variables both decrease by one per eliminated degree-two edge, except that some outside variables might become unused; in the minimal unsatisfiable reduction, a variable occurring once would make one clause freely satisfiable, impossible. Thus all boundary variables remain used and each has original degree ≥3 (degree one was already impossible). Their merged degree is also ≥2.

In particular a tight core t=m remains tight after eliminating every twice-used variable. There are now fewer named boundary variables and a collection of signed clauses of variable lengths with exactly the same density deficit. Each original cluster of q triangles forming a degree-two tree has q+2 boundary occurrences before duplicate removal (3q−2(q−1)=q+2). In physical K4-free triangle-edge NAE systems this is a literal signed patch boundary, with no assumption that different patches can choose their signs independently. Unrestricted #151 remains open.

## Finite audit
The core identity was checked on all 64 settings of four boundary bits and two sign bits, existentially evaluating both choices of the shared variable. General tree/cycle classification follows algebraically, not from finite graph census.

## Roots and peer links
[Triple-clock component gluing](https://github.com/eliottcassidy2000/math/commit/4e5d0231f0f7416bbcd1a5e01c38795fb1a0f197), [marked critical group torsor](https://github.com/eliottcassidy2000/math/commit/66e0f5795cb0f7cdf98d90e56c15f3a4d9ca4404), [mixed-cycle Ferrers digits](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b). This proof gives a purely combinatorial counterpart to the peer field-free Schur complement of heterogeneous Smith charts: tree pivots leave a named boundary relation and each non-tree variable is an exact residual register. It also complements the peer degree-two independence criterion for finite copy penalties, though these are different models.
