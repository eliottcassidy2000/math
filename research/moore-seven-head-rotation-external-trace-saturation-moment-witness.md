# Seven-head split-ladder rotation: 162 trace excluded, complete-orbit saturation and feasible named moments

2026-12-26. Conditional on the order-seven **equitable quotient symmetry** of the 392-leaf full split ladder, as in [external collision constraints](https://github.com/eliottcassidy2000/each-problem/commit/b44489e43c4b9425980f8d04df5923eb184427c3) and [paired ladder constructor](https://github.com/eliottcassidy2000/each-problem/commit/cc547441a17600db0d717350198380db3eb579f2). No symmetry is claimed for arbitrary Moore graph completions. The branch-labelled C and D matrices are the internal-to-external and external-to-external leaf quotient contacts; Q is the full equitable quotient. This note eliminates one character trace branch, derives a sharp local filter in the other, and demonstrates a remaining moment relaxation is feasible.

## 1. The 162 branch fails the individual displacement trace

Use the earlier proof of exactly one fixed exterior branch. The 49 moving exterior branches form seven 7-cycles, each with four moving leaf-cell orbits. Let ρ be the two-rung rotation of order7 on the quotient. The common trace t of Q on all its six nontrivial complex characters is an integer; total trace zero and the trace of Qρ^k give tr(Qρ^k)=−7t for EACH k=1,...,6. Only moving external leaf cells contribute, since the internal weighted contacts change rung parity or shore, and the external heads are independent. In the sum-of-orbit-degrees 162 case, t=−27. Hence for every fixed nonzero k, exactly 27 of 28 moving external leaf-cell orbits have the contact to their own k-shift.

For any one family of seven exterior branches, take branch b and its distinct branch ρ^k b. Each has four size-14 cells. Their interbranch quotient contact is a 4×4 permutation matrix: every physical leaf has exactly one neighbor in the other branch, equitable cell counts are integers, and sizes are equal, so both row and column sums one. Label the cells by their moving orbit. Diagonal entries of this permutation matrix are precisely the self-orbit contacts for that displacement. A permutation cannot move exactly one element, so the total number of missing diagonals across the seven families cannot be one. But 27/28 would require exactly one. Contradiction. The **162 case is excluded**, leaving sum d=72, trace t=−12. This uses the named branch permutation for each displacement, not only the total.

## 2. A complete orbit in the remaining case is saturated and label-aligned

Keep the fixed branch's four leaf cells F_i, each corresponding to one of four internal orbits (indexed by parity and shore). In each moving exterior family label its four orbit types by the fixed cell they are adjacent to: the interbranch permutation makes this bijective, and the rotation keeps F_i fixed.

Let V be a moving leaf-cell orbit of type i in family f and own-orbit degree d (0,2,4,6). Let M_V be its column of four internal orbit intersection counts, nonnegative integers summing to7. Write D0(V,W) for the number of quotient neighbors in orbit W from a representative of V; moving orbits all have size7, so this block is symmetric. Within its family each row sums6; each of the other six moving families contributes a vector of four nonnegative integers summing7. Each fixed branch contributes one neighbor F_i, and F_i has all seven V-cells as neighbors.

Summing the Moore identity on the seven columns of its own orbit gives the diagonal constraint

    ||M_V||² + Σ_(moving W) D0(V,W)^2 = 133−d.        (2)

Indeed the leaf-square expression is 56 on the diagonal and 14−adjacency for each of six other cells of the orbit, totaling 140−d. The fixed exterior cell supplies 7 length-two paths, hence subtract7. Heads do not produce a cross-branch path; their one diagonal contribution was already subtracted from 57 to56.

If d=6, all six same-family contacts are to orbit V, giving norm contribution36. A four-coordinate integer vector summing7 has squared norm ≥13 with equality exactly a permutation of (2,2,2,1). There are seven such vectors in (2): the six other moving families and M_V. Their combined norm≥91, attaining the remaining budget 133−6−36=91 exactly. Thus **all seven vectors are balanced in that exact sense**.

Let a be the short coordinate of M_V and N_j the number of the six other moving families whose short coordinate in D0(V,·) is j. Consider paths from a representative cell of V to fixed F_j. The H-internal contribution is M_V[j] (the fixed cell contacts internal orbit j). The exterior-leaf contribution is 6δ_ij+12−N_j (within own family, 6 if j=i, then six balanced rows). The endpoints are in distinct exterior branches, so the exact length-two count of the quotient is 14−δ_ij. Hence

    (2−δ_aj)+6δ_ij+12−N_j=14−δ_ij,
    N_j=7δ_ij−δ_aj.

Nonnegativity forces a=i, and all six short coordinates j also equal i. Thus **the short coordinate is exactly the label supplied by the fixed branch, simultaneously in every other family and the H profile**. A moving family has 0,1,2 or4 complete orbits: if three are complete then each interbranch 4-permutation fixes three positions, hence all four. This is a sharp necessary saturation profile, not yet a contradiction in the 72 branch.

## 3. First and second orbit moment equations are jointly feasible

In parity/shore indexing a∈{0,1,2,3}, use T=2(parity flip)+4(shore flip), i.e. T_ab=2 if a XOR b=1, 4 if XOR=2, else0. For a moving family f let M_f(a,i) be the size-seven column's intersection with internal orbit a. Each M_f has all row and column sums7. The fixed branch contact path identities and internal Gram imply exactly the [named moment equations](https://github.com/eliottcassidy2000/each-problem/commit/740f93e935655a3192b231ead23e0d9378cf4163)

    Σ_f M_f=14J−I−T,
    Σ_f M_f M_f^T=49I+84J−T²−T.

These equations themselves admit a literal nonnegative integer witness, so they cannot settle the external completion. Here are seven matrices in compact row notation:

    1231 / 1312 / 2131 / 3103
    1321 / 3220 / 1213 / 2023
    1114 / 1330 / 2212 / 3121
    3211 / 2122 / 1231 / 1213
    2302 / 3103 / 0142 / 2230
    3022 / 1231 / 2212 / 1312
    2113 / 1132 / 2401 / 2131.

Found by taking an integral permutation decomposition of 14J−I−T, grouping seven permutations each, then using paired checkerboard 2×2 trades in two matrices (preserving all margins and aggregate entries). A finite search found the zero residual after 4106 attempted moves; the following exact check does not rely on that search.

```js
let F=["1231/1312/2131/3103","1321/3220/1213/2023","1114/1330/2212/3121","3211/2122/1231/1213","2302/3103/0142/2230","3022/1231/2212/1312","2113/1132/2401/2131"].map(s=>s.split("/").map(r=>r.split("").map(Number)));
let sum=x=>x.reduce((a,b)=>a+b,0);
for(let M of F)for(let i=0;i<4;i++)if(sum(M[i])!==7||sum(M.map(r=>r[i]))!==7)throw Error("margin");
for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 let t=i^j, S=sum(F.map(M=>M[i][j])), G=sum(F.map(M=>sum(M[i].map((v,k)=>v*M[j][k]))));
 if(S!==[13,12,10,14][t]||G!==[113,82,80,68][t])throw Error("moment")
}
```

This deliberately stops at aggregate intersection sizes. The full C columns must be actual 7-element subsets of 28 inner cells whose rotated overlaps reproduce the per-displacement equation CC^T=56I+12J−B−B². Moreover C must interact with all external D permutation matrices and their actual Moore collision constraints. The witness makes no claim for those finer equations.

Archive lenses: [quotient trace and row identity](https://github.com/eliottcassidy2000/each-problem/commit/c8558be68004b3f1d2d1dac8e02130b09ef4dc8a); [named square split transfer](https://github.com/eliottcassidy2000/math/commit/db36cfb98bfaee482aade16e07a2676885b98325); [literal boundary subspace](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871); [transported rectangle charge](https://github.com/eliottcassidy2000/each-problem/commit/1c8f4b2bee9428e323d75fbd0a446809f2bf3ee3). The remaining trace72 is conditional, not an unrestricted Moore-57 obstruction.