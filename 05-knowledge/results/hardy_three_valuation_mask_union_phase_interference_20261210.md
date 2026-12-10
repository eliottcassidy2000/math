# Three multiplication targets can remember unit phases that two forget

For [two nonzero targets of different valuation](hardy_two_valuation_mask_union_smith_20261210.md), only the valuations determine the integral Smith form. Three targets already retain a phase from competing elimination paths.

Consider valuations (2,3,4) modulo p^e, e≥5. Write the targets as p²a, p³b, p⁴c with unit parts, and let z=ac/b² in the unit group mod p^(e−4). Put F=φ(p^(e−2)), G=φ(p^(e−3)), H=φ(p^(e−4)). The union has 3F unit factors from its fine pivots. After these, every residual entry is divisible by p², and the number of Smith entries whose p-valuation is exactly 2 equals
```
H                         if 3^d ≠ 1 mod p,
H − H/d                   if 3^d = 1 mod p,
where d is the multiplicative order of z mod p^(e−4).
```
In particular this can change while all three valuations remain the same. Modulo 64 the sets {4,8,16} and {4,8,48} both give 24 units and total rank 30, but their remaining Smith entries are, respectively,
```
8,8,8,8,16,16        and        4,8,8,16,16,16.
```
For an odd example take p=5,e=5: {25,125,625} has four factors of 5-adic valuation 2, while {25,125,1250} has three.

## The phase in the Schur complement

By multiplying row and column unit labels on shell i by constants times a common unit to the power i, normalize a and b to 1. Specifically use total product multiplier κβ^(i+j), with β=a/b and κ=(aβ²)^−1. The third unit label becomes z=ac/b². The resulting row/column relabelings are permutations.

Let S be the F×G incidence matrix for reduction from the fine unit labels to the middle ones, R the G×H reduction to the coarse ones, and P the H×H permutation with entry 1 at (r,z′) when r=z·z′. Thus SᵀS=pI, RᵀR=pI. Use inverse unit labels on columns. In this chart the middle mask enforces equality at the middle level, and the coarse mask inserts P. Write B=RPRᵀ and J=SSᵀ. The fine part uses row shells i=0,1,2 and column shells 2−i. Its block matrix and couplings to exposed shells 3 and 4 are
```
L = [ I      0    0 ],    Fout = [ S       S R P ],
    [ J      I    0 ]            [ S B         0 ]
    [ S B Sᵀ J    I ]            [ 0           0 ]

Fin = [ 0       B Sᵀ   Sᵀ ],    exposed direct block = 0.
      [ 0          0   P Rᵀ Sᵀ ]
```
Rows/columns with identical fine or coarse labels were removed by integer differences; zero directions are padded back at the end. Eliminate L, which is integer unit triangular. Its inverse lower-left corner J²−SBSᵀ displays the competition: two middle steps minus one coarse step. A direct multiplication using the two reduction identities gives the Schur complement
```
[ −p³ I + p² R(3P−P²)Rᵀ     p³(2RP²−RP) ]
[ p³(2P²Rᵀ−PRᵀ)             p⁴(P³−P²)  ].
```
After dividing by p² and reducing mod p, only R(3P−P²)Rᵀ remains. R has full column rank, Rᵀ is onto, and P is invertible, so the rank is the rank of 3I−P. Its kernel on each of the H/d length-d cycles of P is one-dimensional exactly when 3^d=1 mod p. This proves the formula. In the mod-64 example, z changes from identity to a transposition at the coarse level. The two-term paths carry the first genuinely phase-sensitive Smith layer even though no entry of the original three masks overlaps.

## Integral replay for the mod-64 pair

The following forms the compressed 30×30 matrix, eliminates its first 24 unit pivots and applies direct integer Smith reduction to the remaining six rows. The integer reduction here is adapted from [Heraclitus’s companion check](multiplication_mask_union_zero_smith_companion_20261210.md).

```js
function smith(A){
 let n=A.length,k=0,out=[];
 A=A.map(r=>r.map(BigInt));
 const sr=(i,j)=>[A[i],A[j]]=[A[j],A[i]];
 const sc=(i,j)=>{for(let r=0;r<n;r++)[A[r][i],A[r][j]]=[A[r][j],A[r][i]];};
 const ra=(i,j,q)=>{for(let c=0;c<n;c++)A[i][c]+=q*A[j][c];};
 const ca=(i,j,q)=>{for(let r=0;r<n;r++)A[r][i]+=q*A[r][j];};
 for(;k<n;k++){
  let found=false;
  for(let i=k;i<n&&!found;i++)for(let j=k;j<n;j++)if(A[i][j]){sr(i,k);sc(j,k);found=true;break;}
  if(!found)break;
  reduce:while(true){
   for(let i=k+1;i<n;i++)if(A[i][k]){
    ra(i,k,-(A[i][k]/A[k][k]));if(A[i][k])sr(i,k);continue reduce;
   }
   for(let j=k+1;j<n;j++)if(A[k][j]){
    ca(j,k,-(A[k][j]/A[k][k]));if(A[k][j])sc(j,k);continue reduce;
   }
   for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){ra(k,i,1n);continue reduce;}
   break;
  }
  out.push(A[k][k]<0n?-A[k][k]:A[k][k]);
 }
 return out;
}
const residual=(c)=>{let rows=[],cols=[];for(let i=0;i<=4;i++){let p=i<=2?16:i===3?8:4;for(let r=1;r<p;r+=2)rows.push([i,r])}for(let k=0;k<=2;k++)for(let z=1;z<16;z+=2)cols.push([2-k,z]);for(const j of [3,4])for(let z=1;z<(j===3?8:4);z+=2)cols.push([j,z]);const mat=rows.map(([i,r])=>cols.map(([j,z])=>+((i+j===2&&(r-z)%16===0)||(i+j===3&&(r-z)%8===0)||(i+j===4&&(r-c*z)%4===0))));
for(let k=0;k<24;k++)for(let i=k+1;i<30;i++){let s=mat[i][k];if(s)for(let j=k;j<30;j++)mat[i][j]-=s*mat[k][j]};return mat.slice(24).map(r=>r.slice(24));};
for(const c of [1,3])console.log(c,smith(residual(c)).map(String).join(","));
```
