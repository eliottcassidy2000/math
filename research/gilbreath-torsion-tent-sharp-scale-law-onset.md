# Sharp onset and exact period of the mod-five torsion-tent scale law

The [two-slope scale law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) starts exactly at **s=16017**, not just at its safe cutoff 195195. It fails at exactly **50** positive scales. The period 15015 of its correction is minimal.

The last exception s=16016 uses word 812 and baseline half-gap m=3003. Its span is 1,295,294, against the eventual branch's 1,305,304. These are minima in the width-thirteen admissibility census, not claims about occurrences on consecutive primes.

## Exact finite certificate

Use the signed increments [0,1,2,3,4,5,5,4,3,2,1,0], and translate each integrated profile to have minimum zero. Pull back each wheel mask from the reference scale 1: at p∤s, the old parameter is m/s mod p; at p|s, the only allowed baseline is m=0 mod p. These tests suffice because a packet has fourteen prime offsets and only the prime wheels 3,5,7,11,13 matter for its positive half-gaps (the p=2 wheel is automatic).

With T the translated shape sum the span is 2(sT+13m). Compute m₀(s) for the eventual word in each residue class of the period. Its maximum 15015 bounds every trial, and the original shape-sum certificate says all other admissible words have larger T. Thus no exception can occur beyond 13(max m₀−1). To avoid scanning unnecessary m, a challenger below the current best half-span V only needs m≤floor((V−sT)/13). Sort by T and stop below cap one. This examines all ties as well as strict improvements.

The last offset failure for any smaller period need not be guessed. The correction is already M-periodic for M=15015. Any other period has gcd with M also a period, and every proper divisor of M divides M/p for some prime p|M. Translation by M/p changes the correction at s=2 for p=3, and at s=0 for p=5,7,11,13 (residue 0 stands for the positive multiples of M). So none of the largest proper divisors is a period. This proves minimality for the correction, and also for the eventual affine residue-class law because its slopes distinguish the divisibility-by-three regimes.

## Replay

```js
const result=(()=>{const P=[3,5,7,11,13],M=15015;const R=[[1,5,114,2047,8191],[0,28,95,2047,8191]];const I=P.map(p=>Array.from({length:p},(_,x)=>Array.from({length:p},(_,y)=>y).find(y=>x*y%p===1)??0));function permits(s,m,r){for(let i=0;i<5;i++){const p=P[i],a=s%p,b=m%p;if(a===0?b!==0:!(r[i]>>(b*I[i][a]%p)&1))return false;}return true;}
const mc=Array.from({length:M},(_,s)=>{const r=R[s%3===0?1:0];let m=1;while(!permits(s,m,r)){m++;if(m>M)throw Error("CRT");}return m;});const maxm=Math.max(...mc);const inc=[0,1,2,3,4,5,5,4,3,2,1,0],sh=[];for(let w=0;w<1024;w++){let z=[0],j=0;for(const t of inc)z.push(z.at(-1)+(t?((w>>j++&1)?t:-t):0));const mn=Math.min(...z);z=z.map(v=>v-mn);const T=z.reduce((a,b)=>a+b,0);const r=P.map(p=>{let mask=0;for(let m=0;m<p;m++){let a=0,scan=1;for(const v of z){a=(a+2*(m+v))%p;scan|=1<<a;}if(scan!==(1<<p)-1)mask|=1<<m;}return mask;});sh.push({w,T,r});}
const order=sh.sort((a,b)=>a.T-b.T);let latest=0, failures=0,last=[], ties=[];for(let s=1;s<=13*(maxm-1);s++){const c=+(s%3===0),tw=c?155:87,t0=c?25:31,m0=mc[s%M];let val=s*t0+13*m0,best=[tw,m0];for(const {w,T,r} of order){if(w===tw||r.some((u,i)=>u===0&&s%P[i]!==0))continue;if(T<t0)throw Error("lower");const cap=Math.floor((val-s*T)/13);if(cap<1)break;let m=1;for(;m<=cap;m++)if(permits(s,m,r))break;if(m<=cap){const v=s*T+13*m;if(v<val){val=v;best=[w,m];}else if(v===val)ties.push([s,w,m,best]);}}
if(best[0]!==tw){latest=s;failures++;last.push([s,best,2*val,2*(s*t0+13*m0)]);}}
return {maxm,latest,failures,last:last.slice(-16),ties:ties.slice(-8),periodFailures:P.map(p=>{const delta=M/p;return [p,mc.findIndex((m,s)=>m!==mc[(s+delta)%M])];}),maxArgs:mc.flatMap((m,s)=>m===maxm?[s]:[])};})();
if (result.latest !== 16016 || result.failures !== 50 ||
    result.maxm !== 15015 || result.periodFailures.some(([,s]) => s < 0) ||
    JSON.stringify(result.last.at(-1)) !== "[16016,[812,3003],1295294,1305304]") {
  throw Error(JSON.stringify(result));
}
console.log(result);
```
