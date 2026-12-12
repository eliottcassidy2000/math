# The next direction-gluing digit sees cross-ratio: complete F9 classification

For [the prime-field direction split](ramanujan_elliptic_25_frobenius_skew_torsion_and_three_direction_gluing_20261212.md), the integral gluing quotient only sees the number of directions on each side. Does this persist when the field grows by one prime digit? **No.** On the 9×9 board, a 4|6 split reads whether the four directions form a projective F3 subline. A balanced 5|5 split goes further: two geometries have the **same index** 3^46 and still have distinct Smith factors.

## Exact groups

Let k≤5 be the size of the smaller part (interchanging the two halves changes nothing). Each row gives the two exponents in the quotient (Z/9)^a ⊕ (Z/3)^b and counts marked choices of that part. In the balanced rows the two complementary choices are both counted.

| k | Projective shape | a | b | Choices |
|---:|---|---:|---:|---:|
| 1 | all | 8 | 0 | 10 |
| 2 | all | 15 | 0 | 45 |
| 3 | all | 18 | 4 | 120 |
| 4 | F3 subline | 18 | 8 | 30 |
| 4 | not an F3 subline | 17 | 12 | 180 |
| 5 | includes an F3 subline | 19 | 8 | 180 |
| 5 | contains no F3 subline | 15 | 16 | 72 |

In particular the two balanced shapes have mod-three ranks 19 and 15 for the gluing map, even though their marked integral quotients have equal size. The smaller four-set index belongs to the subline, 3^44 versus 3^46 for the other shape.

## Exactly what is being glued

On the integer zero-sum lattice L in functions on F9², a projective direction over F9 groups eight nonzero additive characters (use trace to F3). Distinct directions give disjoint sets of characters. The orthogonal projector onto a selected group of directions is D/9, with D the sum of the integer parallel-line summation matrices for those directions. Therefore the quotient by the two integral intersections with the two rational wings is exactly the image of D mod 9 on L, by the same kernel argument as in the prime case. In particular this setup is over the incidence geometry of F9; it is not a replacement of F9 by the ring Z/9Z. Only the output congruences are taken mod 9.

The standard differences e_j−e_0 give a basis of L. For a direction marked by slope s and linear form ℓ_s, the corresponding matrix entries on this basis are [ℓ_s(i)=ℓ_s(j)]−[ℓ_s(i)=0], where j is a nonzero board point. Add the selected matrices and work mod 9. In the replay, at each step choose a nonzero entry of minimum 3-adic valuation (0 or 1). Its unit part can be inverted and its column cleared by row operations, since it divides every remaining entry. Clearing the pivot row by column operations then has no effect on the remaining block; thus the encoded one-sided elimination still reads the Smith factors. A unit contributes one order-nine factor, a 3-pivot one order-three factor, and the terminal zero matrix contributes nothing to the image.

## Why these labels are geometric, not just a fit to the counts

Use F9=F3(i) with i²=−1. A four-set is an F3 subline iff its cross-ratio is 2 (the only value of P¹(F3) not 0,1,∞); this is unaffected by reordering. Three points specify a unique subline because a projective transformation maps any ordered triple to ∞,0,1, and reordering those three stays in PGL2(F3). Hence there are 30 sublines, and any five-set includes at most one. The 180 containing one are precisely the 30 extensions by a choice of its six exterior directions. The replay independently checks both four-set and both five-set classes are single projective orbits (of sizes 30,180 and 180,72). All 637 marked partitions up to complementary size were checked. This reuses the archive's [projective-subline viewpoint on Paley cards](ramanujan_paley27_quartic_trace_steiner_tetrahedra_reciprocity_20261212.md), but the readout now lives in a two-digit integer projection rather than a quartic character sum. No arbitrary-prime-power classification, Collatz convergence, or Erdős #592 conclusion is asserted.

```js

const add=(a,b)=> (a%3+b%3)%3+3*((a/3|0)+(b/3|0))%9;
const neg=a=>(3-a%3)%3+3*((3-(a/3|0))%3);
const sub=(a,b)=>add(a,neg(b));
const mul=(x,y)=>{const a=x%3,b=x/3|0,c=y%3,d=y/3|0;return ((a*c+2*b*d)%3)+3*((a*d+b*c)%3);};
const inv=x=>[1,2,3,4,5,6,7,8].find(q=>mul(q,x)===1);
const lin=(i,s)=>s===9?i%9:add(mul(s,i%9),i/9|0);
const M=Array.from({length:10},(_,s)=>Array.from({length:81},(_,i)=>Int16Array.from({length:80},(_,j)=>Number(lin(i,s)===lin(j+1,s))-Number(lin(i,s)===0))));
const md=x=>(x%9+9)%9, iv=[0,1,5,0,7,2,0,4,8];
function type(A){
 let p=0,q=0;
 for(let k=0;k<80;k++){
  let a=-1,b=-1,r=2;
  for(let i=k;i<81&&r!==0;i++)for(let j=k;j<80;j++){
   const x=A[i][j],v=x===0?2:x%3===0?1:0;
   if(v<r){a=i;b=j;r=v;if(r===0)break;}
  }
  if(r===2)break;
  if(r===0)p++;else q++;
  [A[k],A[a]]=[A[a],A[k]];
  for(let i=0;i<81;i++)[A[i][k],A[i][b]]=[A[i][b],A[i][k]];
  const z=iv[A[k][k]/3**r];
  for(let i=k+1;i<81;i++)if(A[i][k]){const x=md(A[i][k]/3**r*z);for(let j=k;j<80;j++)A[i][j]=md(A[i][j]-x*A[k][j]);}
 }
 return [p,q];
}
function calc(S){return type(M[0].map((a,i)=>a.map((_,j)=>md(S.reduce((s,k)=>s+M[k][i][j],0)))));}
function all(k){
 const h={};
 function go(S,m,i){if(!m){const key=calc(S).join();const z=h[key]??={n:0,first:S};z.n++;return;}
 for(let j=i;j<=10-m;j++)go([...S,j],m-1,j+1);}
 go([],k,0);return h;
}

const div=(a,b)=>mul(a,inv(b)), diff=(a,b)=>a===9||b===9?1:sub(a,b);
const cr=(a,b,c,d)=>div(mul(diff(a,c),diff(b,d)),mul(diff(a,d),diff(b,c)));
const isSub=S=>cr(...S)===2;
const H={};
for(let k=1;k<=5;k++){
 function go(S,m,i){
  if(!m){
   const num=k===4?Number(isSub(S)):k===5?S.filter((_,j)=>isSub(S.filter((_,h)=>j!==h))).length:0;
   const key=[k,num,calc(S).join()].join(":");H[key]=(H[key]??0)+1;return;
  }
  for(let j=i;j<=10-m;j++)go([...S,j],m-1,j+1);
 }
 go([],k,0);
}
const E={"1:0:8,0":10,"2:0:15,0":45,"3:0:18,4":120,"4:0:17,12":180,"4:1:18,8":30,"5:1:19,8":180,"5:0:15,16":72};
if(Object.keys(H).length!==8||Object.keys(E).some(k=>E[k]!==H[k]))throw Error(JSON.stringify(H));
function orbit(S){
 const H=new Set();
 for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++){
  if(!sub(mul(a,d),mul(b,c)))continue;
  const m=S.map(x=>{const u=x===9?a:add(mul(a,x),b),v=x===9?c:add(mul(c,x),d);return v?mul(u,inv(v)):9;});
  H.add(m.sort((x,y)=>x-y).join());
 }
 return H.size;
}
if([[0,1,2,3],[0,1,2,9],[0,1,2,3,4],[0,1,2,3,7]].map(orbit).join()!=="180,30,180,72")throw Error("projective orbit");

```
