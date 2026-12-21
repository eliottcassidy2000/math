# Exact mixed arithmetic frontier for the expensive Gilbreath rank

Use [the min-plus rank automaton](https://github.com/eliottcassidy2000/math/blob/32f66553f91098c6219d0cebb08510b36668155a/research/gilbreath-unindexed-witness-min-plus-subset-compiler.md), extended by one transition: on a known composite, pay one negative observation to keep the old good/bad masks only (skip the value). On a known prime, the positive observation requires choosing that value, as before. At each candidate keep the least positive cost for the same good mask, bad mask and exact negative expenditure. Every legal witness bank is represented by one sequence of these actions and actual consecutive primes always keep a good path.

To force 14957633 at rank 968185, the exact minimum positive costs with at most 0, 1, 2 or 3 negative observations are **12, 6, 2, 0**, respectively. The forced ranks 968183 and 968209 isolate the relevant block. Optimal witnesses, with minus signs denoting exclusions:
- 0 negatives: the original twelve-prime bank.
- 1 negative: 14957633,14957653,14957681,14957729,14957737,14957771 and −14957741.
- 2 negatives: 14957573,14957633 and −14957561,−14957581.
- 3 negatives: −14957561,−14957581,−14957741, with no positives.

The multiplication receipts are 14957561=3307×4523, 14957581=3433×4357, 14957741=3167×4723. In the usual full local window [967754,968226], excluding just those three composites yields measured width **113** and agreement at row **80** in the bidirectional exact replay, compared with 2359 and 139 originally. This does not minimize the cost of a specific peak width or prove a lower global sieve cutoff.

```js

const seq=[14957561,14957573,14957581,14957633,14957653,14957681,14957699,14957729,14957737,14957741,14957759,14957771,14957801,14957809,14957821,14957827,14957837,14957849,14957863,14957893,14957897,14957947,14958007,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958131];
const word=[0,0,0,0,0,0,1,0,0,0,1,0,0,1,0,1,0,0,1,0,1,0,1,1,1];
const truth=new Set([14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127]);
const rivals=[14957573,14957581,14957653], T=1n<<1n,N=word.length;
const B=[0n,0n];for(let k=0;k<N;k++)B[word[k]]|=1n<<BigInt(k);
function opt(forbid,budget){
 let M=new Map([["1,0",{g:1n,b:0n,cost:0,w:[],pc:0,nc:0}]]),peak=0;
 for(let x of seq){
  let a=B[(x>>1)&1],next=new Map;
  function add(g,b,pc,nc,w){if(nc>budget)return;let key=g+','+b+','+nc,f=next.get(key); if(!f||f.cost>pc)next.set(key,{g,b,cost:pc,w,pc,nc});}
  for(let o of M.values()){
   let d=forbid.has(x)?(o.g&a&T):0n,g=(o.g&a&~d)<<1n,b=((o.b&a)|d)<<1n;
   add(o.g|g,o.b|b,o.pc,o.nc,o.w);
   if(truth.has(x))add(g,b,o.pc+1,o.nc,[...o.w,x]);else add(o.g,o.b,o.pc,o.nc+1,[...o.w,-x]);
  }
  M=next;peak=Math.max(peak,M.size);
 }
 let e=1n<<BigInt(N),ans=[...M.values()].filter(o=>(o.g&e)&&!(o.b&e)).sort((a,b)=>a.cost-b.cost);
 return {peak,final:M.size,cost:ans[0]?.cost,w:ans[0]?.w,nc:ans[0]?.nc};
}

for(let b=0;b<=3;b++)console.log(opt(new Set(rivals),b));
```
For the width check, use [the standard observer](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js) and reject all three composite values in its candidate-edge loop, then fold with mode 2, without an added rank anchor.
