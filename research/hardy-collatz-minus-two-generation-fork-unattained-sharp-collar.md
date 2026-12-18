# The minus rail has an unattained two-generation fork collar

The [positive-rail fork](https://github.com/eliottcassidy2000/math/blob/1fef379134e813b8796539080b8c33004210643c/research/collatz-eligible-two-generation-fork-sharp-149-over-7.md) has sharp minimum 149/7. On the accelerated **3x−1** rail, the corresponding infimum is **64/3**, and it is never attained. In fact every complete eligible two-generation fork with ratio <22 comes from one family, x≡29 mod 36, with ratio ( (64+1/x)/3 ). The allowed family can approach the infimum from above, unlike the 3x+1 family's approach from below.

A fork consists of seven distinct positive odd values prime to 3: a target z, parents x<y, and two parents of each. Arrows point toward z. This is a finite-height reverse-branch obstruction, not a cycle criterion.

## Why the minus family is forced

Two exponents a<b on the parents of z have the same parity. If b−a≥4, then y≥16x−5 and its larger parent is at least (8y+1)/3≥(128x−39)/3>22x. So in a fork of ratio <22 one has y=4x−1. Eligibility then forces x≡2 mod 3 and y≡1 mod 3: x≡0 is forbidden and x≡1 would make y divisible by 3. Thus the two parents of y use odd exponents; if the larger exponent is at least five its height already exceeds 22x. Its two exponents must be (1,3).

Modulo nine the y classes 4 and 1 would respectively kill the exponent-one and exponent-three parent (making it a multiple of 3). So y≡7 mod 9, equivalent to x≡2 mod 9. The parents of x must use even exponents. The exponent-two one is unavailable since 4x+1≡0 mod 9, so the two exponents are at least (4,6), with any larger pair exceeding 22x. Hence the highest vertex is at least (64x+1)/3. If a≥2 then z≤(3x−1)/4 and the ratio to z is at least (256x+4)/(9x−3)>22. So a=1, b=3. Odd z forces x≡1 mod 4; together with x≡2 mod 9 this is x≡29 mod 36.

Conversely those classes give exactly the fork
`z=(3x−1)/2, y=4x−1`,
with grandchildren `(16x+1)/3,(64x+1)/3` on x and `(8x−1)/3,(32x−7)/3` on y. Direct substitution shows all are eligible, distinct, with minimum x and maximum (64x+1)/3. The first is rooted at 43, with parents 29 and 115 and grandchildren 155,619 and 77,307. Its ratio is 619/29; the subsequent ratios decrease toward 64/3. Reflection exchanges the narrow parent classes 7 and 29 modulo 36, but changes the sign of the reciprocal-height correction; it does not preserve attainment.

```javascript
function parents(z,L){let R=[];for(let a=1;a<=15;a++){
 const n=(2**a*z+1)/3;if(n>L)break;
 if(n%2===1&&n%3!==0)R.push([n,a]);}return R
}
let cases=0,best=null
for(let x=1;x<=1500;x+=2)if(x%3){
 for(let a=1;a<=12;a++){
  const z=(3*x-1)/2**a;if(z%2!==1||z%3===0)continue;
  for(const [y,b] of parents(z,x*22))if(y>x){
   const A=parents(x,x*22),B=parents(y,x*22);
   for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let u=0;u<B.length;u++)for(let v=u+1;v<B.length;v++){
    const l=[x,y,z,A[i][0],A[j][0],B[u][0],B[v][0]];
    if(new Set(l).size!==7)continue;
    const W=Math.max(...l),w=Math.min(...l);if(W>=22*w)continue;cases++;
    if(x%36!==29||[a,b,A[i][1],A[j][1],B[u][1],B[v][1]].join()!=='1,3,4,6,1,3'||3*W!==64*w+1)throw Error(l)
    if(!best||W*best[1]<w*best[0])best=[W,w];
   }
  }
 }
}
if(cases!==41||best.join()!=='31339,1469')throw Error([cases,best]);return {cases,best}
```
