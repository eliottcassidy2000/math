# Exact binary Smith rule for the two-color Petersen carrier

This supplies the 2-primary group left open by [the weighted KG(7,3) two-color tree law and odd-prime classification](https://github.com/eliottcassidy2000/math/commit/ce0a1a40bd74e82bb0f547ebbbe0328f8c82e9f3). Let s,t be nonnegative integer weights on the two marked colors, not both zero. Write u=s+t, v=st, and
`F0=v+3u, F1=9v+7u+5, F2=3v+7u+8`.
Set a,b,c to their respective 2-adic valuations. To obtain the full 2-primary group, concatenate these lists of exponents (ignore zeros):

| Component | Repeat | Exponents |
|--|--:|--|
| Petersen −2 | 4 | (1,b−1) if both weights are odd; otherwise (b) |
| Unglued Petersen +1 | 4 | (1,c) if both weights are even; otherwise (1+c) |
| Binary seam | 1 | (1,1) if at least one weight is odd; otherwise (1,1,m,a+c−m) |

Here `m=min(a,c,v₂(s+2)+v₂(t+2))`. The shifted product (s+2)(t+2) is an extra **binary gluing read**, not one of the three determinant factors. When both weights are 0 mod 4 the shifted product clips the smaller remaining valuation at two; when both are 2 mod 4 it can allow four or more digits.

## Integral split before eliminating any 4

Use the three pair-indexed charts and the singleton chart of the Petersen calculation. The full Laplacian has pair diagonal blocks (u+2)I,(s+3)I,(t+3)I, with inter-pair blocks −sI,−tI,−P. The singleton diagonal is 4I; it couples only to the first pair chart by −M and −Mᵀ. Here M is pair–singleton incidence.

Over the 2-adic integers the Petersen −2 band splits from the +1 and +3 bands because the respective root differences 3 and 5 are units. The singleton mean-zero module splits from constants because 5 is a unit. Its image under M is the entire −2 band, with inverse given by Mᵀ/3 there, since MᵀM=3I+J. Taking physical bases x and Mx on those two modules leaves four copies of a 4×4 block. In it the two singleton/first-pair couplings are −1,−3, and the coupling between the other pair charts is +2. Eliminate the first-pair/singleton block, of odd determinant 4u+5. The remaining off-diagonal is `2−4st/(4u+5)`, exactly valuation one, and the diagonal parities are s+1,t+1. The total valuation is b (the determinant is 5F1). This gives the first line.

On the rank-six Petersen complement, `P−I=J/5`. Let h be coordinate sum divided by 5. Choose v with h(v)=1 and let e be the all-ones vector, with h(e)=2. Then e−2v is primitive in the kernel of h. Extend it to a kernel basis with four further vectors. Using (e,v) and those four vectors gives four unglued +1 modes and one glued pair with P=[[3,1],[0,1]]. On the glued pair the singleton maps are M=(2,0)ᵀ and Mᵀ=(4,2); on each unglued mode they vanish. These formulas use the same pair basis on every chart.

On an unglued +1 mode, the 3×3 determinant is 2F2. Modulo 2 the rank is two if at least one weight is odd. With both weights even the rank is one, and some 2×2 minor has valuation one: if u=0 mod 4 use −(u+2)−st; if u=2 mod 4 use s+t(s+3). This proves the second line.

## The closed two-digit seam

The glued block is size seven with one free coordinate, namely the constants. Its right and left null vectors both have unit singleton coordinate (in the left null vector use h on each pair and the identity on the singleton). Unimodular operations therefore isolate a zero row and column by deleting the singleton row and column in the finite part. Reorder the resulting six coordinates by Petersen mode, and the matrix is upper triangular by 3×3 blocks with diagonal modes 3 and 1. Their diagonals are (u+2,s+3,t+3); the off-diagonals are −s,−t,−3 or −1, respectively. The upper-right connector has entries −1 only between the second and third chart coordinates, in both directions. The determinant is 4F0F2.

If at least one weight is odd, both F0,F2 are odd. Each diagonal 3×3 has rank two mod 2 and null vector (1,1,1); the connector pairs these two null lines to zero mod 2. Hence there are exactly two nonunit factors, both valuation one.

If both weights are even, eliminate the two unit entries s+3, one per mode, and divide the remaining 4×4 by two. When s,t differ mod 4, both F0 and F2 have valuation one, so the divided block is a unit matrix up to equivalence, giving four exponents 1. This also fits the stated m-rule. Otherwise let `A=st+5s+3t+6`, which has valuation one. Both diagonal blocks of the divided matrix have first pivot `A/[2(s+3)]`, a unit. Eliminate these two pivots. In the original, undivided presentation the final 2×2 is, up to the common unit 2/A,
```
[ F0   −(s+2)(t+2) ]
[  0       F2      ] .
```
Indeed before dividing by 2(s+3) the cross terms of the 4×4 at those two charts are 0,−s,−s,−4; taking the two scalar Schur pivots gives the shifted product. The first remaining valuation is the minimum of its three nonzero entries' valuations; its determinant gives the other. This supplies the seam list and completes the binary group for all weights.

The replay checks 575 nonzero pairs from the square [0,23]² against the actual reduced 34×34 Laplacian, including zero weights on exactly one color.

```js
const masks=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)masks.push((1<<i)|(1<<j)|(1<<k));
function lap(t,s) {
 const n=masks.length,C=masks.map(()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(masks[i]&masks[j])){
  const p=!(64&(masks[i]|masks[j]))?t:!(32&(masks[i]|masks[j]))?s:1n;C[i][j]=C[j][i]=-p;C[i][i]+=p;C[j][j]+=p;
 }
 return C.slice(1).map(row=>row.slice(1));
}
function padic(M,p,e){
 const r=[],P=BigInt(p);let A=M.map(row=>row.slice()),mod=P**BigInt(e);
 while(A.length&&mod>1n){
  A=A.map(row=>row.map(x=>(x%mod+mod)%mod));let a=0;
  function inv(x){let r=mod,s=(x%mod+mod)%mod,u=0n,v=1n;while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return(u%mod+mod)%mod;}
  for(;a<A.length;a++){
   let ii=-1,jj=-1;
   for(let i=a;i<A.length&&ii<0;i++)for(let j=a;j<A.length;j++)if(A[i][j]%P){ii=i;jj=j;break;}
   if(ii<0)break;
   [A[ii],A[a]]=[A[a],A[ii]];for(const row of A)[row[jj],row[a]]=[row[a],row[jj]];
   const q=inv(A[a][a]);
   for(let i=a+1;i<A.length;i++){
    const s=A[i][a]*q%mod;if(!s)continue;
    for(let j=a+1;j<A.length;j++)A[i][j]=(A[i][j]-s*A[a][j])%mod;
    A[i][a]=0n;
   }
  }
  r.push(a);A=A.slice(a).map(row=>row.slice(a).map(x=>x/P));mod/=P;
 }return r;
}function det(M){
 const A=M.map(r=>r.slice()), n=A.length;let q=1n;
 for(let k=0;k<n-1;k++){
  const v=A[k][k]; if(v===0n)throw Error("zero pivot");
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){const z=v*A[i][j]-A[i][k]*A[k][j];if(z%q)throw Error("Bareiss");A[i][j]=z/q;}
  q=v;
 }return A[n-1][n-1];
}
function v(n,p){let e=0;while(n%p===0n){n/=p;e++;}return e;}
function Sblock(T,J,s,t){
 const n=T.length,M=Array.from({length:3*n},()=>Array(3*n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const d=BigInt(i===j),a=BigInt(T[i][j]),b=BigInt(J[i][j]);
  M[i][j]=(4n*(s+t)+7n)*d+a-b;
  M[i+n][j+n]=4n*(s+3n)*d;M[i+2*n][j+2*n]=4n*(t+3n)*d;
  M[i][j+n]=M[i+n][j]=-4n*s*d;M[i][j+2*n]=M[i+2*n][j]=-4n*t*d;
  M[i+n][j+2*n]=M[i+2*n][j+n]=-4n*a;
 }return M;
}
const types3=[[[[3]],[[10]],1],[[[-2,1],[0,1]],[[0,0],[0,0]],4],[[[1]],[[0]],1]];
const types5=[[[[-2,1],[0,3]],[[0,2],[0,10]],1],[[[-2]],[[0]],3],[[[1]],[[0]],5]];
function valu(a,p,e){return padic(a,p,e).flatMap((n,i)=>i?Array(n).fill(i):[]);}

function glue(s,t){
 const u=s+t,P=[[3n,1n],[0n,1n]],A=Array.from({length:7},()=>Array(7).fill(0n));
 for(let i=0;i<2;i++){
  A[i][i]=u+2n;A[2+i][2+i]=s+3n;A[4+i][4+i]=t+3n;
  A[i][2+i]=A[2+i][i]=-s;A[i][4+i]=A[4+i][i]=-t;
  for(let j=0;j<2;j++)A[2+i][4+j]=A[4+i][2+j]=-P[i][j];
 }
 A[0][6]=-2n;A[6][0]=-4n;A[6][1]=-2n;A[6][6]=4n;
 return A;
}

function predicted(s,t){
 const u=s+t,w=s*t,f=[w+3n*u,9n*w+7n*u+5n,3n*w+7n*u+8n].map(x=>v(x,2n)),[a,b,c]=f;
 const even=s%2n===0n&&t%2n===0n,odd=s%2n===1n&&t%2n===1n;
 const w2=Math.min(a,c,v(s+2n,2n)+v(t+2n,2n));
 const z=even?[1,1,w2,a+c-w2]:[1,1];
 const x=odd?[1,b-1]:[b],y=even?[1,c]:[1+c];
 return [z,[...z,...Array(4).fill(x).flat(),...Array(4).fill(y).flat()].filter(Boolean).sort((a,b)=>a-b)];
}
let checks=0;
for(let s=0n;s<=23n;s++)for(let t=0n;t<=23n;t++)if(s+t){
 const [g,h]=predicted(s,t);
 if(String(g)!==String(valu(glue(s,t),2n,40))||String(h)!==String(valu(lap(s,t),2n,40)))throw Error(String([s,t,g,h]));
 checks++;
}
if(checks!==575)throw Error("tests");
console.log(checks);
```
