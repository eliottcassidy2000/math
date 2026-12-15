# Two endpoints certify the 250-gap returns without a divisibility wheel

In the [same 250-gap source chart](https://github.com/eliottcassidy2000/math/blob/12816195aeb866bfc736e9ae30a60dabe2b65a5f/research/gilbreath-250-mod88-four-local-wheel-checks.md) use ending offsets −18 through +240 from prime 387096383. Keep the two outer labels 387095803 and 387101107 and the ordered residues modulo an even M. Do **not** check any divisibility, comparison sign, or donor height. For every even **126≤M≤214**, the original hot-depth frontier is certified on the whole in-strip output: both local cap-four returns (12 cells from depth 229 and 11 from 230) are unchanged, and every completion reaches cap four by 235. No claim is made about the rest of the prime row.

This is a trade-off with the [mod-43 plus one wheel](https://github.com/eliottcassidy2000/math/blob/a157aa3ab40f3dc3f9bb4c681ddc998365e51a99/research/fermat-gilbreath-250-mod43-one-wheel-two-returns.md) and the mod-88 four-slot chart. It pays with the larger residue modulus rather than a separate divisibility read.

## One unit of slack gives exactly 258 lifts per modulus

All actual gaps except the 250 gap are at most 96. Thus for 126≤M≤248 the least positive residue staircase differs from the actual gap vector only at the marked gap, which is replaced by 250−M. The total span then forces adding precisely one unit M somewhere among the 258 gaps. No counting or CRT assumption about primes is needed. Fold those 258 lifts. At 229 base depth, the joint maximum required cutoffs match exactly the actual vector:
```
offset      224 225 226 227 228 229
cutoff        6   4   4   4   1   2
```
Removing the first row gives the profile for depth 230. This proves safety for all the actual optimal profiles in the strip since none of the available lifts creates a new hot cell outside the actual required cutoffs.

## Bigger can fail

For every even **216≤M≤248**, put the one unit at the gap ending at raw offset −7. It had actual size 44; it becomes 44+M, while the 250 gap becomes 250−M. This compatible lift has a hot cell at (+221,229), outside the actual guard. At M=216 its height is 38; at M=248 it is 78. Then **M≥250** makes the actual raw lift unique and all these failures disappear. The contrast is literal: mod 214 certifies without a wheel, mod 216 does not. No smaller-modulus minimality claim is needed.

No alternative integer lift is asserted to consist of primes. The dynamical conclusion is local to this residue-and-span chart.

## Independent replay

```js
const p0=387096383,L=p0-18000,R=p0+130000,Z=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)Z[j-L]=1;
const P=Array.from(Z).flatMap((v,i)=>v?[]:[L+i]),k=P.indexOf(p0),A=P.slice(k-18,k+241),N=A.length;
if(N!==259||P[k-1]!==387096133||A[0]!==387095803||A.at(-1)!==387101107)throw Error("anchors");
const target={224:6,225:4,226:4,227:4,228:1,229:2};
function staircase(M){
 const r=[A[0]];
 for(let i=1;i<N;i++)r.push(r.at(-1)+1+(A[i]-A[i-1]-1)%M);
 return r;
}
function folded(r,i,M){
 const b=Int32Array.from(r,(x,j)=>x+(j>=i?M:0));
 for(let t=0;t<229;t++)for(let j=0;j<N-t-1;j++)b[j]=Math.abs(b[j+1]-b[j]);
 return b;
}
function hot(b,test){
 for(let d=0;d<=6;d++){
  for(let j=0;j<N-229-d;j++)if(b[j]>4)test(j+211+d,d+1,b[j]);
  if(d<6)for(let j=0;j<N-230-d;j++)b[j]=Math.abs(b[j+1]-b[j]);
 }
}
const exact={};
hot(folded(A,N,0),(j,d)=>{exact[j]=d;});
if(JSON.stringify(exact)!==JSON.stringify(target))throw Error("actual");
for(let M=126;M<=248;M+=2){
 const r=staircase(M);
 if(A.at(-1)-r.at(-1)!==M)throw Error("unit");
 if(M<=214){
  for(let i=1;i<N;i++)hot(folded(r,i,M),(j,d)=>{
   if(d>(target[j]??0))throw Error([M,i,j,d]);
  });
 }else{
  const b=folded(r,11,M);
  if(b[221-211]<=4)throw Error("counterexample");
 }
}
if(staircase(250).join()!==A.join())throw Error("unique");
```
