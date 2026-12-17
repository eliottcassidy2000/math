# The shared-prefix square-repair exclusion extends through 83

Increase the cap in the [same-exponent repair census](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md) from 82 to 83. The six prefix cylinders now give **3,406 marked orbit rows**, up from 1,730. Of the 1,676 new rows, 528 and 804 come from the two 5/13 cylinders and 86 from each of the four 12/13 cylinders. No row survives a single-prime joint screen through 31, let alone the cross-prime CRT test. The scope is unchanged: these are repairs of the named fixed prefixes, not all reverse words.

The certificate does change. The unique minimum bank using only one-endpoint vetoes (one endpoint never square locally) now has size six: {7,11,17,19,29,31}. The old five-bank {7,11,17,29,31} misses two new rows on the 12/13 cylinder with v₀=1525968851543, with refined v equal to 4067834679872 and 5474163097243880. The prime 19 kills both endpoints on each of those rows. The unique minimum bank when both endpoints are observed on one prime orbit still has size five: {11,17,19,29,31}. A cross-prime gluing of both endpoints gives exactly the same optimum; in particular it buys no additional saving here.

Replay: use the source of the linked census through `return RAW;})();`, changing `menus(W,true,82)` to `menus(W,true,83)`. Append:

```js
const P=R[0].phases.map(x=>x.p), N=R.filter(r=>r.cap===83);
if(R.length!==3406||N.length!==1676||[...new Set(N.map(r=>r.Q))].map(q=>N.filter(r=>r.Q===q).length).join()!=="528,804,86,86,86,86")throw Error("rows");
const gcd=(a,b)=>b?gcd(b,a%b):a;
function joint(Q){const N=Q.reduce((s,r)=>s*r.n/gcd(s,r.n),1);
 for(let j=0;j<N;j++)if(Q.every(r=>r.B.includes(j%r.n)))return true;
 return false;
}
function best(k){
 let answer=[];
 for(let m=1;m<256;m++){
  const ix=P.map((_,i)=>i).filter(i=>m>>i&1);
  if(answer.length&&answer[0].length<ix.length)continue;
  if(!R.every(r=>{
   const Q=ix.map(i=>r.phases[i]);
   return k===0?Q.some(a=>!a.L.length||!a.R.length):k===1?Q.some(a=>!a.B.length):!joint(Q);
  }))continue;
  if(answer.length&&answer[0].length>ix.length)answer=[];
  answer.push(ix.map(i=>P[i]));
 }
 return answer;
}
if(JSON.stringify([0,1,2].map(best))!=="[[[7,11,17,19,29,31]],[[11,17,19,29,31]],[[11,17,19,29,31]]]")throw Error("bank");
```
