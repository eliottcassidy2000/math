# A single neutral observer needs field degree only m−1, and this is sharp for m>q+1

Extend [Hadamard's neutral extension-field observer](https://github.com/eliottcassidy2000/math/blob/1c9a9c0668464bfbd1193735d26854c856f227c6/05-knowledge/results/hadamard_neutral_extension_observer_parallel_seam_20261212.md), with the same two internal clones, one new marked seam, and m+1 extra readings. For an isolated m-seam bundle with distinct ports ((m≥2)), one fixed coded observer over F_(q^(m−1)) suffices to recover the **whole pencil**, not necessarily all left and right resolvent entries separately. Conversely if m>q+1, every fixed coded vector over an extension of degree at most m−2 fails for some pair of literal boards, when the old untagged reads stop at pairs and the coded seam is probed only alone and with one original seam. In particular the degree bound is sharp for binary m≥4. The lower bound is for this single neutral contact-vector interface, not for arbitrary multiport or adaptive marked devices.

## Remove one field coordinate without losing the pencil

Write R and S for the base-field marked resolvents, d_i=R_ii, f_i=S_ii, and P_i=d_i f_i, known from old singleton coefficients. Pick a basis beta_1,...,beta_(m−1), and code u by those coefficients at the first m−1 left ports and beta_m=sum beta_j at the last port. The kernel of this coefficient read is exactly the all-ones line.

The observer singleton gives d_z and hence the encoded diagonal sum sum beta_j² d_j, so we know every Delta_i=d_i+d_m. From the mixed pair coefficient with original seam i, multiply by t and subtract d_z P_i: the result is f_i R_new[z,i]². Multiply by t²/P_i. In the squared basis this reads the row A_(i,j)=R_ij²/d_i modulo its constant vector. Consequently the known row differences are C_ij=A_ij+A_ii=A_ij+d_i, including C_ii=0.

Symmetry of R² entrywise (not the matrix square) implies
```
d_i²+d_j²+d_i C_ij+d_j C_ji=0.
```
Substitute d_i=d_m+Delta_i. If some C_ij differs from C_ji, the equation is linear with nonzero coefficient in d_m, so every diagonal and left pair factor is recovered. Divide old parallel pair products to get the right factors as usual.

If all C_ij=C_ji, each equation implies either d_i=d_j or d_i+d_j=C_ij. The second is impossible for distinct ports: C_ij=1/t+O(t^(-2)) while d_i+d_j has zero 1/t term. Thus the actual left diagonal is one common d. The left normalized pair factor is C_ij/d. Choosing any placeholder nonzero diagonal d* therefore rescales *all* left pair factors by a common ratio, and the recovered right factors by its inverse. This common rescaling cancels from the entire pencil. To see it, the normalized determinant on a port set of size l is the sum over matchings, with each used edge weight 1+d_pair. Expand it in d_pair: the coefficient of a matching of size k is the number of unrestricted matchings in a complete graph on l−2k remaining vertices. Mod two this count is 1 at sizes zero and one and 0 thereafter (the recurrence T_n=T_(n−1)+(n−1)T_(n−2)). Therefore the normalized determinant is homogeneous of degree floor(l/2) in the pair factors. The two sides have the same l and their rescalings cancel in every coefficient. The old singletons and baseline supply the rest. The missing field direction is a common factor gauge, not missing spectral information.

## Why two missing directions can conceal a higher coefficient

For any fixed observer u over an extension of degree ≤m−2, its base-field coefficient kernel contains two independent vectors a,b. The alternating matrix D=a b^T+b a^T has rank two and D u=0. Each column index has a two-dimensional label (a_i,b_i). Since m>q+1, either one label is zero or two distinct nonzero labels lie on the same projective line. In either case there are indices i,j with D_ij=0, at least one incident to a nonzero D edge. Let C be the single edge ij of weight one. Compare the two doubled-module boards with internal interaction matrices
```
left H+D, right H+C     versus     left H, right H+C+D.
```
Each module matrix is its interaction matrix tensor J_2 as in the hidden-path example, so all left and right port diagonals are 1/t. All old pair reads agree: C and D have disjoint edge support, and moving D swaps the two factors wherever it changes one. The observer's coded row read agrees since D u=0, and the observer singleton agrees since the diagonal is unchanged. Thus every allowed input is identical.

Yet H can always expose a higher difference. Put g=t^(-2), and on a selected set V write F_A(V)=det(I+t^(-1)A_V). For a selection containing i,j, adding C changes this determinant by g times the determinant after deleting i,j. Thus the split/same difference is g times
```
F_(H+D)(V) F_H(V minus {i,j}) + F_H(V) F_(H+D)(V minus {i,j}).
```
If the rows D_i,D_j differ, choose a third index k with D_ik≠D_jk, let H=0 and V={i,j,k}; the g coefficient inside the display is D_ik²+D_jk²≠0. Otherwise the rows are equal and nonzero. Choose k with D_ik≠0 and a fourth index l. If D_kl=0, set H to the edge j–l and V={i,j,k,l}. The degree-two coefficient in g of the displayed difference is D_ik², from the unique new four-site cross matching. If D_kl≠0, set H to the disjoint edges i–k and j–l, with no edge k–l. Now F_H(V) has degree two with nonzero leading coefficient and F_(H+D)(V minus {i,j}) has degree one with nonzero leading coefficient. The other term has degree at most two, so the difference is nonzero at degree three. This constructs a hidden coefficient for every proposed lower-degree observer.

The field degree and number of marks are different costs. The exact m−1 palette result is finite and does not establish any global integral lift.


## The same budget can be distributed across several palettes

[Euler independently obtained the sharp one-mark degree](https://github.com/eliottcassidy2000/math/commit/f47f196ffd012f765ad3565e4f6cec5561f8aa2f/05-knowledge/results/euler_parallel_seam_coded_calibration_omit_one_port_20261212.md) by omitting a port. The common-gauge approach also allows a **distributed** code: choose several observer vectors, each over its own palette, whose base-field coefficient rows together span the hyperplane perpendicular to the all-ones vector. Decode each block in its own basis. The collective singleton and mixed responses determine the same diagonal and row data modulo constants, so the proof above recovers the pencil. Given extension degrees e_1,...,e_s with sum at least m−1, assign the basis checks e_j+e_m of this hyperplane across the palettes in groups of at most the corresponding degree. This gives a constructive total-degree rather than maximum-degree tradeoff.

The lower proof uses only a two-dimensional joint kernel, so for m>q+1 the total coefficient rank must be at least m−1 even if *all observer–observer pair reads* are allowed (with any number of neutral pairs). Indeed the added off-diagonal resolvent entries between clones from different vectors u,v are t^(-2) u^T R v, with the corresponding diagonals already handled. The same hidden D annihilates every vector in the code, so these additional pair reads do not distinguish the boards either. This does not cover unrestricted higher-rank calibration hardware.

## Binary replay

Every coded vector in F4^4 (256 cases) has a collision for a four-seam binary bundle. The code verifies every old pair on the selected witness and locates a different higher slice; the symbolic D u=0 identity verifies the entire coded observer response.

```js

const m=4,M=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0),I=[0,1,3,2];
const edge=(i,j)=>Array.from({length:m},(_,a)=>+(a===i)*(1<<j)^(+(a===j)*(1<<i)));
const plus=(A,B)=>A.map((a,i)=>a^B[i]);
function minor(A,t,S){let D=S.map(i=>S.map(j=>+(i===j)^((A[i]>>j&1)?t:0)));let b=1;
 for(let i=0;i<D.length;i++){let j=i;while(j<D.length&&!D[j][i])j++;if(j===D.length)return 0;[D[i],D[j]]=[D[j],D[i]];b=M(b,D[i][i]);for(let j=i+1;j<D.length;j++)if(D[j][i]){let v=M(D[j][i],I[D[i][i]]);for(let k=i;k<D.length;k++)D[j][k]^=M(v,D[i][k]);}}
 return b;}
let count=0,types={};
for(let mask=0;mask<256;mask++){
 const u=Array.from({length:m},(_,i)=>mask>>(2*i)&3),dot=v=>u.reduce((z,a,i)=>z^((v>>i&1)?a:0),0);
 const X=Array.from({length:15},(_,i)=>i+1).filter(v=>!dot(v));
 const [a,b]=X,D=Array.from({length:m},(_,i)=>((a>>i&1)?b:0)^((b>>i&1)?a:0));
 if(D.some(x=>dot(x)))throw Error("observer");
 let found=false;
 outer: for(let i=0;i<m;i++)for(let j=0;j<i;j++)if(!(D[i]>>j&1)&&(D[i]||D[j])){
  const C=edge(i,j);
  for(let h=0;h<4;h++){
   const H=h===0?Array(m).fill(0):(()=>{const k=[0,1,2,3].filter(x=>x!==i&&x!==j),[v,w]=k;
    return h===1?edge(i,w):h===2?edge(j,w):plus(edge(i,w),edge(j,v));})();
   const A=plus(H,D),B=plus(H,C),F=plus(A,C);
   const r=(t,S)=>M(minor(A,t,S),minor(B,t,S))^M(minor(H,t,S),minor(F,t,S));
   for(let x=0;x<16;x++){const S=Array.from({length:m},(_,k)=>k).filter(k=>x>>k&1);
    if(S.length<=2&&[1,2,3].some(t=>r(t,S)))throw Error("old pair");
    if(S.length>=3&&[1,2,3].some(t=>r(t,S))){types[S.length]=(types[S.length]??0)+1;found=true;break outer;}
   }
  }
 }
 if(!found)throw Error("no witness "+mask);
 count++;
}
console.log({count,types});

```
