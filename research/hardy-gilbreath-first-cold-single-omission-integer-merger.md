# The first cold integer reunion is at 23: omit 13 versus 17

Here “first” means the least common original prime endpoint at which two distinct single-omission tapes, both anchored at 3 and cold at every earlier tested apex, have **identical entire integer right edges**. The earliest endpoint is 23. At the previous common prime 19 the two edges are
`
omit 13: [1,2,1,1,0]
omit 17: [3,2,1,1,0].
`
They have different heat histories even at this common checkpoint: one nonbinary cell with excess 1 versus two nonbinary cells with excess 3. The half-gap to 23 is 2, the exact midpoint of the only differing old entry. Both right edges become [2,1,1,0,1,1]. Hence each future named parent obtained under common appends agrees too, not just its parity. Earlier common cold-apex values are verified below; the first cold merger is not a claim about the earliest local two-cell cancellation without full-edge equality.

## Minimality

The [exact parity classification](https://github.com/eliottcassidy2000/math/blob/87fd5e51a4cfde28ef558c82b2a83c20c2194d70/research/hardy-gilbreath-single-omission-parity-classes-and-synchronous-mergers.md) requires both omitted primes to be in the same consecutive mod-4 run. The only candidate pairs before a common endpoint of 23 are (7,11) and (13,17). Omitting 7 makes the apex at 11 equal 2, and omitting 11 makes the apex at 13 equal 2. So that first pair is excluded by the anchored cold condition. If that condition is removed, the (7,11) pair already merges at 17. The (13,17) pair has distinct edges at its first common endpoint 19, then merges at 23. This separates the smallest unrestricted history collision from the smallest one that never heated the wall.

The [midpoint merger rule](https://github.com/eliottcassidy2000/math/blob/79da3bd8a09cce741c98ee896f6488799837a5c7/research/gilbreath-thirteen-single-omission-edges-merge-exactly.md) explains the final fold. These are edited finite tapes, not a counterexample to or proof of Gilbreath on all consecutive primes.

```js
const p=[3,5,7,11,13,17,19,23];
const run=(omit)=>{
 let a=[],last=p[0],out={};
 for(const n of p.slice(1)){
  if(n===omit)continue;
  let c=(n-last)/2,b=[c];
  for(const x of a){c=Math.abs(c-x);b.push(c);}
  out[n]=a=b;last=n;
 }
 return out;
};
const [a,b,c,d]=[7,11,13,17].map(run), same=(x,y)=>x.join()===y.join();
if(a[11].at(-1)!==2||b[13].at(-1)!==2||!same(a[17],b[17])||same(a[13],b[13]))throw Error("uncapped pair");
if(Object.values(c).concat(Object.values(d)).some(v=>v.at(-1)>1)||
   c[19].join()!=="1,2,1,1,0"||d[19].join()!=="3,2,1,1,0"||
   c[23].join()!=="2,1,1,0,1,1"||!same(c[23],d[23]))throw Error("cold pair");
```
