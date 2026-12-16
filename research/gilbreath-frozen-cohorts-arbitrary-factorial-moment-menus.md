# Skipping factorial moments does not lower the six crossover budgets

The [consecutive-moment envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/6a4d60079825d0c0e5cf120345cfcc8d929f2b55/abstract-concepts/gilbreath-frozen-cohorts-all-order-sharp-moment-envelopes.md) give the crossover budgets when each side reads an initial segment. Allow each cohort to read *any subset* of its factorial moments, with its total known. At each of the six true cutoffs, the initial segment of a given size still maximizes the winning cohort's sharp lower bound and minimizes the other cohort's sharp upper bound. No cheaper budget appears, but many non-prefix menus tie the required **cost**.

| Winner over runner-up | Cutoff | Minimum reads by side | Different pairs of optimal-size menus that certify |
| --- | ---: | ---: | ---: |
| 0 over 1 | 33331 | (6,7) | 1549 |
| 0 over 2 | 1231 | (7,8) | 1063 |
| 0 over 3 | 547 | (8,8) | 41 |
| 1 over 2 | 499 | (9,9) | 10 |
| 1 over 3 | 373 | (10,8) | 1 |
| 2 over 3 | 359 | (9,8) | 1 |

For example at 33331 the winner can read orders 1–6 while the runner-up reads 1–6 and 8, skipping 7. For **all six** timings together the minimum is still 35 reads, with allocation (8,10,9,8), but there are **41** different shared menus. The last three cohorts must read all their moments; exactly 41 of the first cohort's eight-order selections pass, all already determined by its comparison against cohort 3 at 547.

## Why the replay certifies the exact envelope

If the cohort is supported on 0,…,M and k moments are read, use candidate support M−k,…,M for the lower bound; for the upper bound replace its lowest knot by 0. Solve the exact moment equations for the weights on those k+1 points, including the total. The replay checks they are nonnegative. Separately interpolate the clearance function at those same knots using just the observed binomial basis columns. The signed dual residual is checked at *every* count 0,…,M. Thus each candidate is feasible and meets a matching dual bound. The method does not assume an arbitrary skipped-order interpolation has the right sign, and the checks here are at the named cutoffs, not a universal optimality claim.

Comparison uses the raw weighted cohort measures, not a separately normalized probability per cohort. Classes represented by hypothetical extremizers need not arise from a physical prefix or have integer weights. This is a CRT summary budget, not a prime-packet count.

## Exact replay

Use the integer W construction from the [frozen-cohort replay](https://github.com/eliottcassidy2000/math/blob/2164d377c4bb533d84d21ea2930f694467a55340/research/gilbreath-frozen-cohorts-all-order-asymptotic-moment-expansion.md): take the JavaScript up to `let J=W...`, set its sieve cutoff X to 33331, and append below. All comparisons below are exact.

```js
function solve(A,B){
 let n=B.length,M=A.map((v,i)=>[...v,B[i]]),old=1n;
 for(let c=0;c<n-1;c++){
  let i=c;while(i<n&&M[i][c]===0n)i++;if(i===n)throw Error("singular");
  [M[c],M[i]]=[M[i],M[c]];const p=M[c][c];
  for(i=c+1;i<n;i++){for(let j=c+1;j<=n;j++){let v=M[i][j]*p-M[i][c]*M[c][j];if(v%old)throw Error("Bareiss");M[i][j]=v/old;}M[i][c]=0n;}old=p;
 }
 let D=M[n-1][n-1];if(D===0n)throw Error("singular");const Y=Array(n).fill(0n);
 for(let i=n-1;i>=0;i--){let v=M[i][n]*D;for(let j=i+1;j<n;j++)v-=M[i][j]*Y[j];if(v%M[i][i])throw Error("backsolve");Y[i]=v/M[i][i];}
 if(D<0n){D=-D;for(let i=0;i<n;i++)Y[i]=-Y[i];}
 return {D,Y};
}
const C=Array.from({length:12},(_,n)=>Array.from({length:12},(_,k)=>{
 if(k>n)return 0n;let t=1n;for(let j=1;j<=k;j++)t=t*BigInt(n-j+1)/BigInt(j);return t;
}));
const f=Array(12).fill(0n),F=new Map();f[0]=1n;F.set(359,[...f]);
for(const p of P.filter(p=>p>359&&p<=33331)){
 for(let j=11;j>=0;j--)f[j]=BigInt(p-12-j)*f[j]+(j?BigInt(j)*f[j-1]:0n);
 if([373,499,547,1231,33331].includes(p))F.set(p,[...f]);
}
function bounds(g,upper,p){
 const M=11-g,w=W[g],mom=Array.from({length:M+1},(_,r)=>w.reduce((a,b,j)=>a+b*C[j][r],0n));
 const f=F.get(p),R=[];
 for(let mask=0;mask<1<<M;mask++){
  const L=[0];for(let j=1;j<=M;j++)if(mask>>(j-1)&1)L.push(j);
  const k=L.length-1,T=Array.from({length:k+1},(_,i)=>i+M-k);if(upper)T[0]=0;
  const A=L.map(r=>T.map(j=>C[j][r]));
  const {D,Y}=solve(A,L.map(r=>mom[r]));if(Y.some(x=>x<0n))throw Error("primal");
  if(!L.every((r,i)=>T.reduce((v,j,l)=>v+C[j][r]*Y[l],0n)===D*mom[r]))throw Error("moment");
  const {D:E,Y:U}=solve(T.map((_,i)=>L.map((_,j)=>A[j][i])),T.map(j=>f[j]));
  for(let j=0;j<=M;j++){
   const z=U.reduce((v,u,i)=>v+u*C[j][L[i]],0n)-f[j]*E;
   if(upper?z<0n:z>0n)throw Error("dual");
  }
  R.push({mask,k,N:Y.reduce((v,y,i)=>v+y*f[T[i]],0n),D});
 }
 const B=Array.from({length:M+1},(_,k)=>R[(1<<k)-1]);
 for(const a of R){
  const b=B[a.k],z=a.N*b.D-b.N*a.D;
  if(upper?z<0n:z>0n)throw Error("prefix not optimal");
 }
 return {R,B};
}
const G=(a,b)=>a.N*b.D>b.N*a.D, out=[];
let shared=null;
for(const [i,j,p,x,y,count] of [[0,1,33331,6,7,1549],[0,2,1231,7,8,1063],[0,3,547,8,8,41],
                                [1,2,499,9,9,10],[1,3,373,10,8,1],[2,3,359,9,8,1]]){
 const A=bounds(i,false,p),B=bounds(j,true,p),V=[];
 for(const a of A.B)for(const b of B.B)if(G(a,b))V.push([a.k,b.k]);
 const opt=V.filter(([x,y])=>!V.some(([a,b])=>a<=x&&b<=y&&(a<x||b<y)));
 if(JSON.stringify(opt)!==JSON.stringify([[x,y]]))throw Error("minimum");
 let n=0;for(const a of A.R.filter(z=>z.k===x))for(const b of B.R.filter(z=>z.k===y))n+=+G(a,b);
 if(n!==count)throw Error("count");
 if(i===0){
  const Bfull=B.B.at(-1),masks=A.R.filter(a=>a.k===8&&G(a,Bfull)).map(a=>a.mask);
  shared=shared?shared.filter(a=>masks.includes(a)):masks;
 }
 out.push([i,j,p,x,y,n]);
}
if(shared.length!==41)throw Error("shared menus");
console.log(out,shared);
```
