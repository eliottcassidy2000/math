# A 33-phase exact clock for three named harmonics

For spectral lines {0,δ,2δ}, the correlated horizon is at most **28π/(11δ)**, strictly below the [seven-phase Fano construction](https://github.com/eliottcassidy2000/math/blob/5e60f6edec7f90f0043c5f5f9a1a701ba42f3e80/research/riemann-artin-two-harmonic-fano-clock.md) at 18π/(7δ) and the independent optimum 8π/(3δ). This is an upper bound, not an optimality claim. The clock has 28 distinct atoms and trades the Fano construction's lower atom count for a shorter horizon.

In units of 2π/(33δ), take the following six triples of barycentric times, each summing to 42, and permute uniformly conditional on choice of triple:
```
(6,7,29)   (0,18,24)   (13,14,15)
(0,17,25)  (7,7,28)    (14,14,14).
```
The first two coordinates are X,Y and the third is unused time. If a,b,c are the three coordinates in phase units (multiply ticks by 2π/33), the column of an orbit is
```
[1, Σcos a, Σsin a, Σcos 2a, Σsin 2a,
 cos(a−b)+cos(b−c)+cos(c−a)]^T.
```
Here each Σ runs over a,b,c. Let A be the matrix with these six columns. Use exact weights A^(-1)(1,0,0,0,0,0)^T; approximate values in the displayed order are (.108681,.386595,.055224,.108911,.252259,.088329). The sums of the first and second harmonics vanish by design. By permutation symmetry, any admissible moment with only two distinct frequency levels reduces to one of those vanishing harmonic marginals (or its conjugate, times a fixed phase). For three distinct levels subtract 1 from all three indices: the moment becomes the symmetric average of exp(i(a−b)), times a fixed phase. The last row makes it zero. This covers all 18 off-diagonal characters of the named spectrum, not just the rays.

## Exact positivity certificate

The seven determinants (A and its six Cramer replacements) are approximately
```
0.58987986, 0.06410871, 0.22804484, 0.03257582,
0.06424425, 0.14880264, 0.05210360.
```
Verify positivity without relying on floating point using the code below. The constant pi truncates π at 30 decimals, with error less than 10^-30 (e.g. by Machin's formula and alternating arctangent series). Every angle is reduced below 7 before summing into its sine and cosine. The Taylor tail beyond degree 60 is below 10^-28; each fixed-point multiplication contributes at most 10^-30 and its amplification in the remaining exponential series is bounded by exp(7)<1100. Together with angle truncation the error of each matrix entry is less than 10^-22. Every determinant perturbs by less than 6!·6·4^5·10^-22 by expanding as products. The code checks the strictly positive rational lower margin 0.032 for the approximating determinants, so Cramer's rule gives positive exact weights.

```js
const S=10n**30n, pi=3141592653589793238462643383279n;
function cs(k){
 const x=2n*pi*BigInt((k%33+33)%33)/33n;
 let ct=0n,st=0n,t=S;
 for(let i=0;i<=60;i++){if(i%4===0)ct+=t;
  if(i%4===1)st+=t;if(i%4===2)ct-=t;if(i%4===3)st-=t;
  t=t*x/(BigInt(i+1)*S);
 }
 return [ct,st];
}
const R=[[6,7,29],[0,18,24],[13,14,15],[0,17,25],[7,7,28],[14,14,14]];
const col=R.map(k=>[S,...[1,2].flatMap(m=>[0,1].map(j=>k.reduce((v,x)=>v+cs(m*x)[j],0n))),cs(k[0]-k[1])[0]+cs(k[1]-k[2])[0]+cs(k[2]-k[0])[0]]);
function det(A){if(A.length===1)return A[0][0];let v=0n;
 for(let i=0;i<A.length;i++)v+=(i%2?-1n:1n)*A[0][i]*det(A.slice(1).map(row=>row.filter((_,j)=>j!==i)));
 return v;
}
const D=A=>det(A.map((_,i)=>A.map(c=>c[i])));
const ds=[D(col),...col.map((_,i)=>D(col.map((v,j)=>i===j?[S,0n,0n,0n,0n,0n]:v)))];
if(ds.some(x=>1000n*x<32n*S**6n))throw Error("sign margin");
```

This construction is a finite exact spectral readout for named lines, not a statement about Artin zero locations or full arithmetic descent.
