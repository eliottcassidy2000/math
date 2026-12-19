# Nine elementary rules lift a periodic half-sample in the free two-site model

Combine the [256-rule moving-edge eligibility test](https://github.com/eliottcassidy2000/math/blob/f982b4e39759fb7db1d554dd50b1a127a422d83f/research/hardy-all-elementary-rules-singleton-frontier-eligibility.md) with the [Rule 30 next-mark decoder](https://github.com/eliottcassidy2000/math/blob/ac0dd6c6e31fa8c0f62af7a2e998e8af93693d43/research/rule30-alternating-center-all-periodic-gap-tails-excluded.md). Among the 16 elementary rules whose left input is permutive, **exactly nine** have this property: if a center compelled to alternate has an eventually periodic zero-phase sample at its right neighbor, the complete right-neighbor trace must eventually be periodic. The quantifier here is over **all two-site right strips driven by free exterior bits**, not trajectories with a fixed initial condition.

The nine are **15, 30, 45, 60, 75, 195, 210, 225, 240**. The other seven have strips with the same periodic sample but freely choosable different odd-tick bits in successive identical blocks.

## Proof for the nine

Write f(l,c,r)=l XOR h(c,r). There are exactly 16 four-bit tables h. At center-zero sample ticks retain state s=b+2d, where b and d are the first two bits to its right. Apply f twice, with center inputs 0 and 1 and independent exterior bits. Each transition records the intermediate bit z and next state q. This is the entire model: every allowable path is realized by choosing the two exterior inputs that label its successive transitions.

- For 15, 60, 195, 240, the pair (q,z) is a function of s alone. Every trajectory in a finite functional graph is eventually periodic.
- For 45, z=1−b_next on every edge.
- For 75, state 3 has no predecessor. On all other states z=1−b.
- For 210, state 2 has no predecessor. On all other states z=0.
- For 225, z=(1−b)b_next on every edge.
- For 30, the two zero states alternate and a following mark forces the last zero's state. The next mark therefore decodes every intervening bit; an endless all-zero tail is periodic as well.

Thus periodic samples lift in all nine, even when that sample has no marks.

## Refutations for the other seven

A word below lists a closed sequence of two-site states including its return. The two displayed loops have the same sequence of sample bits b but different intermediate z words. Concatenate them in a non-eventually-periodic binary choice sequence. Because they share a starting state and duration, both the periodic sample and the nonperiodic intermediate trace are realized.

| Rules | First loop | Second loop |
|---|---|---|
| 90, 105, 150, 165 | 0 0 0 | 0 2 0 |
| 120 | 0 1 1 3 0 | 0 1 3 3 0 |
| 135 | 0 1 0 | 0 3 0 |
| 180 | 1 1 1 | 1 3 1 |

These are free-exterior countermodels, not claimed counterexamples from the public singleton or even extensions to a whole line.

## Which lift proofs meet a full-speed left vacuum edge?

For inversion of left inputs, use f(l,c,r)=l XOR h(c,r) to recover l from the next c and the two old bits c,r. An eventual common temporal period for two adjacent columns then propagates left with unchanged starting time. If the singleton's left edge grows at full speed relative to the uniform background, compare the resulting period at its new edge with the background ahead of the previous edge, taking the common period also divisible by the background period. This gives a contradiction. The eligibility test leaves **only Rules 30 and 210** in the intersection with the nine lift rules; both have a fixed-zero background. This conclusion is conditional on center alternation and on eventual periodicity of its sampled neighbor. Failing this particular strip test for another rule says nothing by itself about that rule's fixed-center period.

## Replay

```js
const loops=[[90,165,150,105].map(r=>[r,[0,0,0],[0,2,0]]),
 [[120,[0,1,1,3,0],[0,1,3,3,0]],[135,[0,1,0],[0,3,0]],[180,[1,1,1],[1,3,1]]]].flat();
const hard=[];
for(let h=0;h<16;h++){
 const f=(l,c,r)=>l^((h>>(2*c+r))&1);
 let rule=0;for(let u=0;u<8;u++)rule|=f(u>>2,u>>1&1,u&1)<<u;
 const F=(s,c,e)=>f(c,s&1,s>>1)|(f(s&1,s>>1,e)<<1);
 const E=Array.from({length:4},(_,s)=>[0,1].flatMap(a=>[0,1].map(e=>{const x=F(s,0,a);return [F(x,1,e),x&1];})));
 const row=loops.find(g=>g[0]===rule);
 if(row){
  const labels=w=>w.slice(1).map((q,i)=>{const hit=E[w[i]].find(x=>x[0]===q);if(!hit)throw Error("path");return hit[1];}).join("");
  if(row[1].slice(0,-1).map(x=>x&1).join()!==row[2].slice(0,-1).map(x=>x&1).join()||labels(row[1])===labels(row[2]))throw Error("twin");
 } else {
  const incoming=new Set(E.flat().map(z=>z[0]));
  const pred={45:(s,q)=>1-(q&1),75:s=>1-(s&1),210:()=>0,225:(s,q)=>(1-(s&1))*(q&1)}[rule];
  if(pred){for(const s of incoming)for(const [q,z] of E[s])if(z!==pred(s,q))throw Error("decode");}
  else if(rule!==30&&E.some(a=>new Set(a.map(String)).size!==1))throw Error("functional");
  let v=0,ok=true;const seen=new Set();
  while(!seen.has(v)){seen.add(v);if(f(v,v,1-v)===f(v,v,v))ok=false;v=f(v,v,v);}
  if(ok)hard.push(rule);
 }
}
if(hard.sort((a,b)=>a-b).join()!=="30,210")throw Error("eligibility");
```
