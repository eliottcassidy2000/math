# No actual 68-gap cap-seven odd run starts at or below 10^23

The full bounded alphabet {2,6,10,14} has [admissible ceiling 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md). Extend [Hadamard's finite exclusion through 10^22](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md) by a factor of ten in height. **For all actual prime starts ≤10^23, the ceiling is at most 67.** This does not show that 67 occurs, and is not the same as [the stronger ceiling 66 at lower height 10^21](https://github.com/eliottcassidy2000/math/blob/37bfb588a5d8ccd501915f1bab5eeceb24370cd1/research/hadamard-gilbreath-cap-seven-67-excluded-through-10e21.md).

Use the shared prime offsets in each of the six forced start classes (r mod 223092870), from the [full extremal replay](https://github.com/eliottcassidy2000/math/blob/1c5c8d88ceb4f9e1db1776431661ca7260b39c0d/research/hardy-gilbreath-68-gap-word-switch-components.md). An actual prime run must have every compulsory mark prime. Sieve only those common marks through p=281, deliberately not attempting to certify any skipped composite.

| r | Marks | Bounded CRT leaves | Left after p≤281 |
|---:|---:|---:|---:|
|35612363|59|32,873,311|0|
|35612371|59|26,299,645|0|
|84228701|60|45,487,866|0|
|138863537|60|45,488,359|1|
|187479907|59|19,635,060|0|
|187479911|59|32,873,899|0|

There is just one survivor, with r=138863537 and k=105124022578967. Its start is (N=23452419903086688528827). The mark at offset 632 is compulsory on this phase, and

    N+632 = 307 · 76392247241324718337.

This finishes the exclusion with no probable-prime assumption. Independently, the full 288-word phase is already impossible at this start using only 29 and 31, which together strike a mark in every word.

## Bounded CRT replay

Use (N'=r+223092870k) so the searched quotient k is at most 448243818818593 and ordinary exact integer arithmetic suffices for quotients and modular operations. At each selected prime, precompute for every prior residue the allowed increasing multipliers j. A child is k+jM, the least nonnegative representative modulo the enlarged CRT period. Stop if it exceeds the cap; subsequent lifts cannot decrease it. When the accumulated period exceeds the quotient cap there is at most one representative per residue. The final accumulated period is used only for that comparison, never as an inexact quotient or modulus for a later branch.

Take A as the array of {r,req} from the full wheel replay (req is the intersection of full offsets for each phase) and call audit(A,10n**23n,281). The order of the join primes is a performance choice only.

```js
function audit(A,N,Pmax=251){
const M0=223092870,primes=[];for(let p=29;p<=Pmax;p+=2){let ok=true;for(let j=3;j*j<=p;j+=2)if(p%j===0){ok=false;break;}if(ok)primes.push(p);}
const out=[];
for(const {r,req} of A){
const lim=Number((N-BigInt(r))/BigInt(M0));if(lim<0||!Number.isSafeInteger(lim))throw Error("bound");
const Q=primes.map(p=>{const a=new Uint8Array(p).fill(1);for(let h=0;h<p;h++)if(req.some(x=>(r+M0%p*h+x)%p===0))a[h]=0;return {p,a,g:a.reduce((s,x)=>s+x,0)}});
Q.sort((a,b)=>Math.log(a.g)/Math.log(a.p)-Math.log(b.g)/Math.log(b.p));
const prefixes=[],S=[],joins=[];let m=1,k=0;
while(m<=lim){const {p,a,g}=Q[k++];const D=[];for(let t=0;t<p;t++){const J=[];let z=t;for(let w=0;w<p;w++){if(a[z])J.push(w);z=(z+m%p)%p;}D.push(Uint16Array.from(J));}S.push([p,m,D]);joins.push(p);m*=p;}
const tail=Q.slice(k).sort((a,b)=>a.p-b.p),pa=tail.map(x=>x.p),tests=tail.map(x=>x.a);
let leaves=0, maxReject=0, surv=[];
function rec(h,i){if(i===S.length){leaves++;let j=0;for(;j<pa.length;j++)if(!tests[j][h%pa[j]]){maxReject=Math.max(maxReject,pa[j]);return;}surv.push(h);return;}
 const [p,m,D]=S[i],row=D[h%p];for(let j=0;j<row.length;j++){const x=h+row[j]*m;if(x>lim)break;rec(x,i+1);}
}
rec(0,0);out.push({r,lim,leaves,maxReject,joins,surv});}
return out;
}
```
