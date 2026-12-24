# Named pair ledger for the cospectral triangle reversal

In the [regular cospectral witness](https://github.com/eliottcassidy2000/each-problem/commit/1e7c0d36e663e0cfb8a097fd9f67ca33fb486613), a single triangle reversal changes the two unrestricted theta registers J=Σ A_ij(A²)_ij(A³)_ij and C=Σ((A²)_ij)³. Here is their direct local transport, including which pairs carry each change. No full matrix powers after the flip are required.

Write the initial skew matrix in triangle/exterior blocks as A=[[E,B],[-Bᵀ,D]]. A reversal replaces E by −E. Define
```
Y=EB, Z=BD, U=E²−BBᵀ, W=D²−BᵀB,
R=EY+BW, Q=EZ, F=BDBᵀ, T=BᵀY.
```
For each unordered endpoint pair take its contribution to the **ordered** aggregate (so include a factor of two). The changes after minus before are:
```
pair            ΔJ                                    ΔC
triangle i,j    4 E_ij U_ij F_ij                       0
cross i,x      −4 B_ix (Y_ix R_ix + Z_ix Q_ix)        −12 Z_ix² Y_ix − 4 Y_ix³
exterior x,y    4 D_xy W_xy T_xy                       0
```
Indeed the mixed block of A² is Z+Y and that of A³ is R+Q, with Y,Q the odd parts in E. On the triangle block of A³ the even part is −F; on the exterior block the change is +2T. Both square diagonal blocks are unchanged. These facts give the ledger by one multiplication; diagonal entries do not contribute changes.

Since each exterior column of B has three signs, its Y column is either zero or has entries 2,−2,0. Thus the cubic-Y part of ΔC always cancels within that column. Name the plus and minus sites a,b in that column; its residual contribution is exactly −24(Z_ax²−Z_bx²). Also T_xy=0 if either B column is constant or if their minority vertices agree. Otherwise write B_x=σ_x(1−2e_a) and B_y=σ_y(1−2e_b); then T_xy=4σ_xσ_y E_ab. The exterior part is literally a signed comparison of minority labels, not an anonymous Gram trace.

## Witness replay

For the source’s n=9 reversal on 012, ΔJ decomposes as −128 inside, 0 mixed, −128 outside. The mixed total hides canceling named terms. The four exterior contributions, on 45,47,56,67, are −48,−48,−16,−16 respectively. The only exterior columns with nonzero net ΔC are 4 and 6: −192 and −576. Thus ΔJ=−256, ΔC=−768, and Δ(6J−C)=−768. Since the spectra agree, this gives ΔW6=−4/945.

```js
const replay=()=>{
const rows=[156,105,58,480,202,337,389,294,23];
const S=rows.map((v,i)=>rows.map((_,j)=>i===j?0:v>>j&1?1:-1));
const transpose=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((v,x,k)=>v+x*B[k][j],0)));
const plus=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j]));
const neg=A=>A.map(r=>r.map(x=>-x));
const E=S.slice(0,3).map(r=>r.slice(0,3)),B=S.slice(0,3).map(r=>r.slice(3)),D=S.slice(3).map(r=>r.slice(3));
const Bt=transpose(B),Y=mul(E,B),Z=mul(B,D),U=plus(mul(E,E),neg(mul(B,Bt))),W=plus(mul(D,D),neg(mul(Bt,B)));
const R=plus(mul(E,Y),mul(B,W)),Q=mul(E,Z),F=mul(Z,Bt),T=mul(Bt,Y);
const inside=[],outside=[],cross=[];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let x=4*E[i][j]*U[i][j]*F[i][j];if(x)inside.push([i,j,x]);}
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let x=4*D[i][j]*W[i][j]*T[i][j];if(x)outside.push([i+3,j+3,x]);}
for(let i=0;i<3;i++)for(let j=0;j<6;j++){
 let J=-4*B[i][j]*(Y[i][j]*R[i][j]+Z[i][j]*Q[i][j]),C=-12*Z[i][j]**2*Y[i][j]-4*Y[i][j]**3;
 if(J||C)cross.push([i,j+3,J,C]);}
const sum=(a,k)=>a.reduce((s,r)=>s+r[k],0);
const J=sum(inside,2)+sum(outside,2)+sum(cross,2),C=sum(cross,3);
return {inside,cross,outside,subtotals:[sum(inside,2),sum(cross,2),sum(outside,2)],J,C,contrast:6*J-C}
};
console.log(replay());
```
