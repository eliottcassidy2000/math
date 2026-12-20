# A 68-gap cap-seven odd run cannot start at or below 10^22

The all-height admissible ceiling for consecutive-prime gaps in {2,6,10,14} is [68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md). Its 3,904 extremal words force [six start phases modulo 223,092,870](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md). The intersection of the prime marks of all words in each phase has 59 or 60 marks. Using only these compulsory marks, a bounded CRT search rules out every start at or below **10^22**, extending the [2.23×10^20 exclusion](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md). This makes 67 an upper bound for actual runs starting in this range; it is not a claim that 67 is achieved.

Each compulsory offset h removes the start residue −h mod p, for each prime p between 29 and 503. Every start in the six phases is larger than all those sieving primes. CRT first adjoins nine primes at which the compulsory list leaves particularly few choices. More precisely, when joining residue b mod p to r mod M, its only child is r+Mk with k the least nonnegative solution to kM=b−r mod p. This is the least nonnegative representative of the child progression; discard it if it exceeds the height cap. At the ninth new prime the modulus exceeds the cap. Then each remaining representative is an actual individual start and is checked against the remaining small primes. The ordering heuristic does not affect the exclusion. No probabilistic primality test is used.

| Start phase | Necessary marks | Individual starts after CRT | Largest successful rejection prime |
|---:|---:|---:|---:|
|35612363|59|3,286,342|181|
|35612371|59|2,629,146|181|
|84228701|60|4,548,540|211|
|138863537|60|4,549,418|193|
|187479907|59|1,962,020|199|
|187479911|59|3,286,645|199|

All 20,262,111 final representatives fail. This proves a finite exclusion of the extremal length only, not a bound of 67 at all heights or the Gilbreath conjecture.

## Replay

Run the six-phase replay linked above through its declaration of W. Convert each admissible word to offsets relative to its start, and group by its CRT phase in an object B keyed by the six residues (the `a` computed in that replay). Append the following and call `audit(B,10n**22n)`. Node's BigInt arithmetic tracks representatives without rounding.

```js

function audit(B,N){
 const M0=223092870n, primes=[];for(let p=29;p<=503;p++)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))primes.push(p);
 let out={};
 for(let [a,W] of Object.entries(B)){
  let req=W[0].filter(x=>W.every(w=>w.includes(x)));
  let Q=primes.map(p=>{let seen=new Set(req.map(x=>(p-x%p)%p)),good=Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));return {p,q:BigInt(p),seen,good};});
  Q.sort((a,b)=>(Math.log(a.good.length)/Math.log(a.p))-(Math.log(b.good.length)/Math.log(b.p)));
  let steps=[],staticFails=0,surv=[],firstFail={},touched=0;
  let M=[M0];for(let {q} of Q)M.push(M.at(-1)*q);
  let inverse=Q.map(({p,q},i)=>{let m=Number(M[i]%q),z=1;while((z*m)%p!==1)z++;return z;});
  function go(r,i){steps[i]=(steps[i]||0)+1;if(M[i]>N){
    touched++;
    for(let j=i;j<Q.length;j++){let {p,q,seen}=Q[j];if(seen.has(Number(r%q))){firstFail[p]=(firstFail[p]||0)+1;return;}}
    surv.push(String(r));return;
   }
   let {p,q,good}=Q[i],s=Number(r%q);for(let g of good){let u=(g-s+p)*inverse[i]%p,rr=r+BigInt(u)*M[i];if(rr<=N)go(rr,i+1);}
  }
  go(BigInt(a),0);out[a]={req:req.length,steps,touched,surv,largestReject:Math.max(...Object.keys(firstFail).map(Number)),crt:Q.slice(0,steps.length-1).map(x=>[x.p,x.good.length])};
 }
 return out;
}

const expected=[3286342,2629146,4548540,4549418,1962020,3286645];
const result=Object.values(audit(B,10n**22n));
if(result.length!==6||result.some((r,i)=>r.surv.length||r.touched!==expected[i]))throw Error("exclusion");
```
