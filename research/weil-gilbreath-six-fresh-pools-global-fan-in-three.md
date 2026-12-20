# Six fresh pooled reads need and achieve raw fan-in three globally

For the original [twelve-toggle Pascal plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), with one silent lie and a cap of six distinct queries, the least maximum fan-in is **three** once all raw sites are available. The upper bound even has five fixed opening pools and at most one adaptive repair, using [Littlewood's classification](https://github.com/eliottcassidy2000/math/blob/bfbcbe5a310868bfe73d0546eb1a1cace10d72b0/research/littlewood-gilbreath-delayed-pooled-feedback-locality.md). The lower bound is [Euler's exact exclusion of singleton/pair policies](https://github.com/eliottcassidy2000/math/blob/1daa7d9cf3a75946e19fdb458b0665843b8cbb4a/research/euler-pascal-six-attempts-need-a-three-coordinate-pool.md). If limited to raw sites {1,2,3,4,12}, the [six-attempt optimum instead needs fan-in four](https://github.com/eliottcassidy2000/math/blob/f0f29c2934aac4daf3597d1e14da79a56a9a4f3b/research/weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md).

Normalize against the reference. In order, read raw masks [3,5,14,2056,2184]. Accept if all agree, reject if two or more disagree. On one disagreement, read the corresponding mask [33,65,134,2176,2048] and accept exactly on a match. No repair repeats an opening mask. The worst-branch total raw incidence is 15; no global optimality is claimed for incidence.

```js
const pop=x=>x?1+pop(x&(x-1)):0;
const rows=[3,5,14,2056,2184], repairs=[33,65,134,2176,2048], A=2062;
function P(x) {
 let y=0;
 for(let i=0;i<12;i++)
  for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}
 return y;
}
let n=0,max=0;
for(let x=0;x<4096;x++){
 if(x!==A&&pop(x)>3)continue;
 const d=P(x^A);
 for(let lie=0;lie<=6;lie++){
  let depth=0,cost=0,S=new Set();
  function ask(q){if(S.has(q)||pop(q)>3)throw Error(q);S.add(q);cost+=pop(q);return (pop(q&d)&1)^Number(++depth===lie)}
  const hits=rows.map(ask).flatMap((a,i)=>a?[i]:[]);
  const accept=hits.length===0||hits.length===1&&!ask(repairs[hits[0]]);
  if(accept!==(x===A)||depth>6)throw Error([x,lie]);
  max=Math.max(max,cost);n++;
 }
}
if(n!==2100||max!==15)throw Error([n,max]);
```

The raw displacement is P times the toggle displacement, with P lower triangular. Using the same physical marks in the transposed model is not this problem. This is a finite parity certificate, not a claim on the full prime seed.
