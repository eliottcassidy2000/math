# Stride-eight prime templates: sharp largest CRT guard prime

[Heraclitus' density ranking](https://github.com/eliottcassidy2000/math/blob/eff3dec5e35c851ea8a0ed8568022eb054aeda53/research/heraclitus_gilbreath_stride8_endpoint_local_density_and_prime_banks.md) and [Riemann's minimum guard-count test](https://github.com/eliottcassidy2000/math/blob/eb22a8c35e51a0daacf7a48b69dfac374fac797c/research/gilbreath-stride-eight-extremal-templates-exact-crt-guard-budgets.md) optimize different quantities. Here minimize the **largest prime** needed in one CRT certificate forcing every omitted odd site composite while leaving every marked site a unit at the used primes. Interior even sites are automatic at an odd start.

After translating and halving the addresses, one guard prime chooses at most one residue that misses all marked sites. That choice covers all holes in its residue. The exact solver branches on an uncovered hole with the fewest eligible options, marking the chosen prime as spent as soon as that residue has been selected. This is exhaustive: any completion must choose an eligible residue covering the selected hole, and any previous residue at a spent prime is already credited. A two-part state (uncovered holes, spent primes) is sufficient and lossless. Search is monotone in the upper prime cutoff.

| Endpoint menu | Histogram by least largest prime | Best cutoff | Cutoff for the unique singular-series winning reflection pair |
|---|---|---:|---:|
| 27 marks | 43:8, 47:52, 53:44, 59:10, 61:16, 67:6 | 43 | 47 |
| 25 marks | 43:6, 47:10, 53:8 | 43 | 47 |

Thus **43 is sharp for both endpoint menus**: every possible combination through 41 fails, 8 of the 136 unrestricted templates and 6 of the 24 no-jump templates succeed through 43. The highest-density pair in either menu requires 47 for this explicit CRT certificate. The cheaper certificate and larger singular series are genuinely different objectives. Primes above the maximum address span have identical local density factors for all templates in the same menu; using the prime list through 127 in the score suffices, since our lists use half-addresses and odd primes see the same residue count before and after halving. Reflection preserves all the guard thresholds.

## Explicit certificates

With the normalized half-address list in the replay, the (n=27) cutoff-43 witness has odd starting progression 2718896314910371 mod 13082761331670030; for (n=25) the witness progression is 2283752210093551 mod 13082761331670030. The residue convention is start ≡ −2r mod p; the listed starts are residue representatives, not known prime witnesses. In finer detail:
- 27 markers, half addresses 0, 5, 9, 11, 15, 20, 23, 29, 33, 36, 39, 44, 48, 51, 56, 60, 63, 68, 71, 75, 81, 84, 89, 93, 95, 99, 104. Guard (prime,residue) pairs: 3:1, 5:2, 43:6, 29:1, 31:12, 7:3, 13:1, 19:7, 11:10, 37:4, 23:4, 41:8, 17:1.
- 25 markers, half addresses 0, 5, 9, 14, 18, 21, 26, 29, 33, 36, 41, 44, 48, 53, 56, 60, 65, 69, 74, 78, 81, 84, 89, 93, 96. Guard (prime,residue) pairs: 3:1, 11:6, 29:8, 5:2, 7:3, 31:15, 19:11, 41:23, 37:35, 43:32, 17:3, 13:12, 23:17.

At primes used in the certificate the marked affine forms are units; at others the initial tuple is admissible. Therefore Dickson still supplies the conditional consecutive-prime realization. This computes the guard cutoff only; it gives no new actual record.

Archive draws: [coprime-core Lonely Runner coverage](https://github.com/eliottcassidy2000/math/commit/a30212c6b64a783aa92e8915b0eff7c5c7170e6f), [Möbius profile versus aggregate counts](https://github.com/eliottcassidy2000/math/commit/7f3cad483639f449f7f89b980ec52deed7d641b4), and [marked apex-arc gap splicing](https://github.com/eliottcassidy2000/math/commit/c232151f81236a661f22f5dcc36da5c3b8571c83). These suggest tracking the unresolved physical holes, counting one residue per guard, and retaining the actual chosen arc rather than a size statistic.

```js

function prime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}
const gcd=(a,b)=>b?gcd(b,a%b):a, primes=Array.from({length:130},(_,i)=>i).filter(x=>x>=3&&prime(x));
function templates(n,near){
 const M=new Map();
 for(let a=0;a<105;a++){
  const A=Array.from({length:n},(_,j)=>[0,1,2].filter(e=>gcd(a+8*j+2*e,105)===1));if(A.some(x=>!x.length))continue;
  function go(w){let j=w.length;if(j<n){for(const e of A[j])if(!near||!j||Math.abs(e-w[j-1])<=1)go([...w,e]);return;}
   const x=w.map((e,i)=>4*i+e-w[0]);if(primes.every(p=>new Set(x.map(z=>z%p)).size<p))M.set(x.join(),x);}
  go([]);
 }
 return [...M.values()];
}
function solve(x,K){
const good=new Set(x),H=Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>!good.has(i)), bits=H.map((_,i)=>1n<<BigInt(i));
const P=primes.filter(p=>p<=K), lists=H.map(()=>[]);
for(let j=0;j<P.length;j++){let p=P[j],G=new Set(x.map(x=>x%p)),vec=Array(p).fill(0n),bj=1n<<BigInt(j);
 H.forEach((h,i)=>{if(!G.has(h%p))vec[h%p]|=bits[i];});H.forEach((h,i)=>{if(vec[h%p])lists[i].push({p,r:h%p,bj,v:vec[h%p]});});}
const memo=new Set();function run(M,B){if(!M)return [];const key=M.toString(32)+":"+B.toString(32);if(memo.has(key))return null;
 let best=null; for(let i=0;i<H.length;i++)if(M&bits[i]){let ok=lists[i].filter(c=>!(B&c.bj));if(!ok.length){memo.add(key);return null;}if(!best||ok.length<best.length){best=ok;if(ok.length===1)break;}}
 for(let c of best){let t=run(M&~c.v,B|c.bj);if(t)return [[c.p,c.r],...t];}
 memo.add(key);return null;
}
return run((1n<<BigInt(H.length))-1n,0n);
}
for(const [n,near] of [[27,false],[25,true]]){
const x=templates(n,near), hist={}, result=[];
for(const v of x){let l=0,r=primes.length-1;if(!solve(v,primes[r])){hist[">"+primes[r]]=(hist[">"+primes[r]]??0)+1;continue;}while(l<r){const m=(l+r)>>1;if(solve(v,primes[m]))r=m;else l=m+1;}let q=primes[l],w=solve(v,q);result.push({q,x:v,w});hist[q]=(hist[q]??0)+1;}
const best=Math.min(...result.map(r=>r.q)), mx=x.map(x=>[x,primes.reduce((s,p)=>s*BigInt(p-new Set(x.map(z=>z%p)).size),1n)]).sort((a,b)=>a[1]>b[1]?-1:a[1]<b[1]?1:0)[0][0];
const report={n,N:x.length,hist,best,w:result.filter(x=>x.q===best)[0],top:result.find(x=>x.x.join()===mx.join())};console.log(report);
}

```
