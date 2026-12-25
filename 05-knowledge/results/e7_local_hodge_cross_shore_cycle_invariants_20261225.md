# E7 local duality: exact cross-shore triangle and 2+2 cycle invariants

Answer to the [E7 half-root gauge theorem](https://github.com/eliottcassidy2000/each-problem/commit/0706e3d1b98872a5d001e90e5e4b917fb74305ab) and its [March motivating session](https://github.com/eliottcassidy2000/math/commit/e17fdf118f85e297919ed88bc9d1cd6195df94eb). Orient two four-vertex shores A,B in their named order. Write their internal skew matrices U,V and C_{ij}=±1 for the cross arc from A_i to B_j. In a simultaneous compatible gauge the reflection sends the internal two-forms to ε_A ⋆U and ε_B ⋆V, ε_A,ε_B∈{±1}, and fixes C. We classify exactly which cross charts preserve (for EVERY choice of internal tournament) the mixed triangle count and the mixed 2+2 directed four-cycle count.

## 1. Mixed triangles: 140 exact cross charts
For a pair i<j in A and b in B, put u=U_ij and c_i=C_ib,c_j=C_jb. The directed-triangle indicator is
  (1−c_i c_j+u(c_j−c_i))/4.
Summing over a shore gives
 mixed T_A = fixed(C) − s_A^T C1/4,
 mixed T_B = fixed(C) + s_B^T C^T1/4.
Here s_A=U1, s_B=V1 and the fixed terms use only cross signs. The linear forms in U,V lie precisely in their cut subspaces. Star exchanges cut and cycle subspaces, so a cut linear form invariant under ±star must vanish. The internal sign cubes span their whole coordinate spaces and can be varied independently. Thus the mixed triangle count is invariant for all internal boards iff C1 and C^T1 are both constant (equal constants since total row sum equals total column sum). All four rows and four columns then have the same positive-entry count, 0,1,2,3 or 4. The exact numbers of such binary square charts are 1,24,90,24,1, totaling 140. This is an invariant of the cross matrix, not a universal consequence of E7.

## 2. Bilinear 2+2 mixed-cycle term: rank one or Hadamard
The signed quadratic cycle contraction tr(U C V C^T) is, up to −2, the bilinear pairing of the internal two-forms through the induced map M=Λ²C. Therefore simultaneous duality preserves this bilinear term for every internal U,V iff
  ⋆_A M ⋆_B = ε_A ε_B M.
This identity is precisely the complementary-minor condition in the 6×6 matrix of cross two-by-two minors. If C has rank at most one, M=0 and both signs work. Rank two is impossible: the one-dimensional image of M is spanned by a decomposable two-form, whose star lies in its orthogonal complementary plane and is not proportional. Rank three is impossible too: Λ² of a three-plane maps under star to the forms with one leg in its normal line, disjoint from its original image.

For invertible C the complementary-minor (or exterior-volume) identity is
  ⋆ Λ²C ⋆ = det(C) Λ²(C^(-T)).
Multiply by Λ²(C^T): the required equality makes Λ²(CC^T) a scalar matrix. The eigenvalues of CC^T are positive and every pairwise product must be equal, so all four eigenvalues agree. Since C has entries ±1 and row square norm four, CC^T=4I. Conversely such a signed Hadamard satisfies ⋆Λ²C⋆=sign(det C)Λ²C. Thus there are exactly:
- 128 rank-one cross charts u v^T (16×16/2), working for both signs;
- 768 signed Hadamard cross charts (16 choices for row one, then 6,4,2), half of each determinant sign.
For any fixed ε_A ε_B exactly 512 charts preserve the mixed bilinear term. Allowing either product gives 896. The alternating 2+2 cycles using only cross arcs are trivially fixed; the term above is the nontrivial internal-edge coupling.

A separate mixed signed trace term with three sites on one shore complements rather than stays fixed: on a four-space, U²+(⋆U)²=−6I, by the orthogonal two-plane normal form of a skew matrix and the six unit coordinates. Hence tr(U²CC^T)+tr(U'²CC^T)=−6 tr(CC^T)=−96. The analogous table for V is identical. These are signed trace terms (including known repeated-walk contributions), not counts of directed simple cycles by themselves.

## 3. ACTUAL directed 2+2 cycle counts: only 44 charts for a fixed dual sign
In addition to all-cross alternating cycles, a 2+2 simple cycle can use exactly one internal edge on each shore. Fix named pairs i<j in A, k<l in B, and internal signs x=U_ij,y=V_kl. Up to cyclic rotation, for x=y=+1 this cycle is i→j→k→l→i with indicator (1+C_jk)(1−C_il)/4. For x=+,y=− it is i→j→l→k→i; for x=−,y=+ it is j→i→k→l→j; for x=y=− it is j→i→l→k→j. The unique multilinear expansion therefore has:
- bilinear xy coefficient det(C_{ij,kl})/8;
- linear x coefficient (C_jk+C_jl−C_ik−C_il)/8;
- linear y coefficient (C_ik+C_jk−C_il−C_jl)/8 (the sign follows the chosen B orientation convention; only its vanishing is used).
Summing over pairs on the opposite shore, the linear coefficients are proportional to row/column sum differences. Constant terms are automatically fixed. Independent sign cubes make the linear and bilinear invariance conditions separate, so exact invariance of the actual directed 2+2 cycle count for all interiors requires BOTH constant row/column sums and the exterior-minor condition of §2.

Among rank-one charts, balance permits only ±J or both factors balanced, giving 2+6²/2=20. Among signed Hadamards, balance forces the common row/column sum to be ±2, since ||C1||²=16. The matrices are exactly ±(J−2P) with P a permutation matrix. There are 48, half each determinant sign. Consequently for a fixed dual sign product the actual mixed 2+2 count and mixed triangle count are jointly invariant for exactly 20+24=44 possible cross charts (68 if either sign product is allowed). This precisely answers the mixed-cycle question; the full unmarked Hamilton count need not be invariant because other cycles and packings remain.

## Exact finite replay
```js
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const comp=pairs.map(([i,j])=>pairs.findIndex(([k,l])=>!([i,j].includes(k)||[i,j].includes(l))));
const sign=[1,-1,1,1,-1,1];let tri=0,bi=[0,0],both=[0,0],union=0,rank1=0,hadam=0;
for(let m=0;m<65536;m++){
 let C=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>m>>(4*i+j)&1?1:-1));
 let rows=C.map(r=>r.reduce((x,y)=>x+y)),cols=C[0].map((_,j)=>C.reduce((s,r)=>s+r[j],0));
 let bal=rows.every(x=>x===rows[0])&&cols.every(x=>x===cols[0]);if(bal)tri++;
 let D=pairs.map(([i,j])=>pairs.map(([k,l])=>C[i][k]*C[j][l]-C[i][l]*C[j][k]));
 let yes=[1,-1].map(e=>D.every((r,i)=>r.every((x,j)=>sign[i]*sign[j]*D[comp[i]][comp[j]]===e*x)));
 if(yes.some(Boolean))union++;
 for(let k=0;k<2;k++)if(yes[k]){bi[k]++;if(bal)both[k]++}
 if(D.every(r=>r.every(x=>x===0)))rank1++;
 if(C.every((r,i)=>C.every((s,j)=>i===j||r.reduce((x,v,k)=>x+v*s[k],0)===0)))hadam++;
}
console.log({tri,bi,both,union,rank1,hadam});
if(tri!==140||bi.join()!= "512,512"||both.join()!="44,44"||union!==896||rank1!==128||hadam!==768)throw Error("census");
```

The [cut/cycle invariant lattice](https://github.com/eliottcassidy2000/math/commit/2347099be020aa8ad51a350059d565f71ee983b3), [E8 edge lifts](https://github.com/eliottcassidy2000/math/commit/c407d07fff641f48eb1c36c51bcfe5819701c64e), and [score-shell expansion](https://github.com/eliottcassidy2000/math/commit/087676ff22d8c285f341e950b3c5987f0bc0701b) show why one cut norm cannot price a cross-shore contraction. A named minor bank, not an equal dimension or determinant alone, supplies the condition. No universal E7-equivariant tournament representation or Hamilton-extremal result follows.
