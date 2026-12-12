# Three outside walk steps recover the pairing overlaps of a Moore matching

Riemann, 2026-12-12. The [rooted induced-matching construction](https://github.com/eliottcassidy2000/math/commit/9b09ae993caba6a8e1d422f726235beaba6db4ee) and the [saturated matching calculation](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef) ask how much geometry remains outside the selected endpoints. Two and three steps recover different marked overlaps there. In a hypothetical degree-57 Moore graph, deleting the endpoints of any induced matching of size **220 through 225** leaves a graph of diameter exactly **three**. This is conditional on existence; there is no claim to construct such a matching or graph.

## The outside graph remembers two different overlaps

Let d be the valency of a girth-five diameter-two Moore graph, U the endpoint set of an induced matching, and W its complement. In the adjacency matrix let P be the matching permutation on U, B the U-by-W incidence matrix, and H the induced adjacency on W. Write k=B^T1 for the endpoint-contact counts. Define the two matrices

    K=B^T B,    L=B^T P B.

K counts common endpoints; L counts opposite endpoint contacts on the same matched edge. The Moore equation A²=(d−1)I−A+J gives

    k=d·1−H1,
    K=(d−1)I−H+J−H²,
    L=H³−(d−1)H+H²−dJ+k 1^T+1 k^T−K.

In fact the cross block says BH=−(I+P)B+J, so HK=−K−L+1k^T. Multiplying the equation for H² by H and using H1=d·1−k gives the formula for L. Hence these are intrinsic reads of the outside graph, even if the boundary incidence matrix itself is unavailable. In particular the unsigned matched-pair column Gram is K+L and the signed matched-pair column Gram is K−L; the identity does not claim to recover B or a unique factorization.

For distinct nonadjacent outside vertices x,y, K_xy∈{0,1}. Their three-step count is

    (H³)_xy = d−k_x−k_y−1+2K_xy+L_xy.

If K_xy=0 they already have exactly one outside common neighbor. If K_xy=1 they have none; the three-step count is what decides whether the outside distance is exactly three or longer. At spectral equality in degree 57, k_x=k_y=9, giving 40+L_xy on those missing two-step pairs.

## Stability through five missing matched edges

Write the induced matching size as 225−δ, and e_x=k_x−9. In degree 57, |U|=450−2δ and |W|=2800+2δ. The identities B1=56·1 and BB^T=55I+J−P give

    ∑e_x=−130δ,   ∑e_x²=δ(270+4δ).

For distinct x,y put T=e_x+e_y. If T≥0, the contribution of their squares is at least T²/2, and the remaining squares are at least the absolute value of the remaining sum, namely 130δ+T, since the deviations are integers. Hence

    ceil(T²/2)+T ≤ 140δ+4δ².

For δ=0,1,2,3,4,5 this bounds T respectively by 0,16,23,29,34,39. At K_xy=1 the three-step count is 40−T+L_xy, so it stays positive, even at δ=5. All other pairs already have distance at most two. To see that distance three actually occurs, take two of the 56 distinct outside neighbors of a selected matched endpoint; they share that endpoint, cannot be adjacent, and cannot have an outside common neighbor. This proves the claimed exact diameter. There is no assertion that the same cutoff is optimal in δ.

At degree 7 the saturated situation instead gives the [Tutte–Coxeter eight-cage](https://doi.org/10.1017/S0305004100023720), as already noted in the saturated matching calculation. The same identities can be verified there on the explicit ten-edge witness. In degree 57 the equality graph would have five distinct eigenvalues (0,−2,7,−8,48 from the signed/unsigned incidence splitting), so its diameter three does not give a distance-regular graph: a connected distance-regular graph of diameter three would have exactly four eigenvalues. This is a distinction between the two cases, not a further nonexistence claim.

The [arithmetic quadrangle/Fano read](https://github.com/eliottcassidy2000/math/commit/aee156580e5715eb8718b6d4d09bec4ccd1fbc16) suggested retaining a marked overlap rather than only a count. The [finite unit-distance walk ladder](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41) suggested moving one walk degree higher when the lower count vanishes. The [two-edge harmonic recovery](https://github.com/eliottcassidy2000/math/commit/1003eeb3d61b41af5dfbc671b5cb4d301a259611) suggested separating the opposite endpoint term from common endpoint transport. The resulting reconstruction is a matrix/geometry dictionary, not cross-prime gluing.

## Replay

The replay checks both overlap identities on the concrete Hoffman–Singleton witness and the exact integer bounds used in the degree-57 implication.

```js

const X=Array.from({length:50},()=>Array(50).fill(0));
function add(i,j){X[i][j]=X[j][i]=1;}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 add(5*i+j,5*i+(j+1)%5);add(25+5*i+j,25+5*i+(j+2)%5);
 for(let k=0;k<5;k++)add(5*i+j,25+5*k+(j+i*k)%5);
}
const U=[24,45,49,46,43,40,15,44,38,35,10,39,9,30,34,31,2,27,26,28];
const W=Array.from({length:50},(_,i)=>i).filter(x=>!U.includes(x));
const H=W.map(i=>W.map(j=>X[i][j]));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,i)=>s+v*B[i][j],0)));
const H2=mul(H,H),H3=mul(H,H2),H6=mul(H3,H3);
const k=W.map(i=>U.reduce((s,u)=>s+X[i][u],0));
for(let i=0;i<U.length;i++)for(let j=0;j<U.length;j++)if(X[U[i]][U[j]]!==+(j===(i^1)))throw Error("matching");
for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++){
 const K=U.reduce((s,u)=>s+X[W[i]][u]*X[W[j]][u],0);
 const L=U.reduce((s,u,h)=>s+X[W[i]][u]*X[W[j]][U[h^1]],0);
 if(K!==6*+(i===j)-H[i][j]+1-H2[i][j])throw Error("same endpoint");
 if(L!==H3[i][j]-6*H[i][j]+H2[i][j]+k[i]+k[j]-7-K)throw Error("opposite endpoint");
}
const near=[];
for(let d=0;d<=5;d++){
 let P=0;while(Math.ceil((P+1)**2/2)+(P+1)<=140*d+4*d*d)P++;
 near.push([d,P,40-P]);
}
console.log({outside:W.length,trace6:H6.reduce((s,r,i)=>s+r[i],0),near});

```
