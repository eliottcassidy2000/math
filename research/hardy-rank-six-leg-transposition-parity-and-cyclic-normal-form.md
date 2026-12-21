# Rank-six probe corners: no leg transposition, including twisted ones

For a putative seven-probe witness, let T:A×B×C→F₂ be its trilinear corner with each leg of dimension six. Each nonzero contraction on each leg has rank five. For the parameter leg this is the corank-one condition; for the other legs it follows from injectivity and then surjectivity of the two null-partner maps (see [the two-border argument](./shannon-tower-maximal-uniform-bank-ddho-and-cyclic-symmetry-obstruction.md)).

An extended linear symmetry can permute the three legs, with an isomorphism between each pair of corresponding spaces. The kernel of its map to S₃ is the leg-preserving autotopism group. Use [Hadamard's leg-preserving triviality theorem](https://github.com/eliottcassidy2000/math/blob/e4a2f0c0e684b1e03c698910caf9d5f48bfefb4a/research/hadamard-rank-six-probes-no-fixed-free-jordan-involution.md). Consequently a lift of a transposition or three-cycle has the same order as its leg permutation.

## A twist along the fixed leg forces an even-rank slice

Suppose an order-two symmetry swaps B and C. The swapping maps are inverses, so identify the two spaces along one of them. On A it leaves an involution H, and on slices it says M(Ha)=M(a)ᵗ. If H is nonidentity choose a with w=(H+I)a nonzero. Then
```
M(w)=M(a)ᵗ+M(a).
```
This is alternating in characteristic two and has even rank, contradicting rank five. This eliminates the nontrivial fixed-leg twist **without a census**.

If H=I, every M(a) is symmetric. The diagonal read D(x)=T(−,x,x) on the common swapped space is linear. Its image spans A* because a nonzero annihilator a would give an alternating rank-five M(a). Thus D is injective. Contracting at each nonzero x on the swapped space determines a unique nonzero f(x) on the other swapped leg annihilating the slice against all of A. Symmetry between these two legs gives f²=I, so f has a fixed point on the odd set of 63 nonzero vectors. Then D(x)=0, contradiction. This strengthens [Euler's fully symmetric obstruction](https://github.com/eliottcassidy2000/math/blob/0260349b084995ce25a6e23fbd3fd21117e279a0/research/euler-rank-six-probe-no-symmetric-three-leg-chart.md): a **single** untwisted transposition suffices.

## Only cyclic-only or fully asymmetric remain

An order-three symmetry cycling A,B,C has coordinate maps U:A→B, V:B→C, W:C→A with WVU=I. Transport a basis of A by U and VU; all three coordinate transitions then become identity. Thus every possible cycle can be searched in an ordinary cyclic chart. A *genuine* cyclic twist (nonidentity return on a leg) would give a nonidentity leg-preserving autotopism, which has already been excluded. The full extended linear symmetry group of any passing witness is therefore either trivial or C₃; these conclusions do not assert that either type of witness exists.

## An exact smaller search for the cyclic lane

In a cyclic chart just (6³+2·6)/3=76 independent tensor bits remain. The kernel relation T(v,f(v),−)=0 and cyclic symmetry give the left-partner map f⁻¹. A single bilinear border U(v,f(v))=1 for each nonzero v supplies both borders by taking the other read to be U(f⁻¹(v),v). This U is necessarily nondegenerate: a nonzero left radical row is impossible, and the square matrix must then also have trivial right radical. All entries of U change by *congruence*, not by independent row and column gauges in a cyclic chart. It is not justified to set U=I.

Equivalently, for each nonzero v require det B(v)=0 and
```
tr(U(v,-) adj(B(v)) D(v)) = 1,
```
where the expression is scalar (trace is dispensable), B(v) has input coordinates x and paired output y, and D(v) is the column with entries U(e_i,v) in the output chart. Indeed det zero together with nonzero adjugate pairing forces rank exactly five; adj(B(v)) is f(v)f⁻¹(v)ᵗ once the null maps are known to be permutations. More precisely, starting from these scalar tests the two border evaluations are both 1 on the appropriate kernels, so the usual injectivity argument gives the permutations and validates the cyclic identification. No determinant tests under independent leg rechartings are needed. The cyclic restriction and this one-border system give an exact search formulation (not an exclusion). A witness lacking cyclic symmetry still needs the unrestricted tensor and the two independent border forms.

The alternating-rank obstruction concerns this finite binary rank-five corner, not eventual stabilization of an automorphism tower.
