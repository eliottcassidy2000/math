# Noisy adaptive M3c rotation reads are within a constant of the sphere bound

[Gauss's fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/efd38f650a9d58168b75da121de5a88ba9ea1e3b/research/m3c-unit-tournament-rotation-sharp-noisy-edge-budget.md) turns a fiber of R rotations into a circle of cut states. Every nontrivial interval of states can be read by an actual marked arc, and its endpoint chunks give distinct physical arcs realizing the same partition. Keep e wrong answers and s identifiable erasures, with at least 2e+s+1 available arcs per pair of endpoint chunks. This holds, for example, if their minimum size m has m²≥2e+s+1. No physical arc is read twice.

Let q be the least integer with `R sum_(j=0)^e binom(q,j) ≤ 2^q`. Then the optimal worst-case budget lies between

```
q+s   and   q+s+(2e+1) ceil(log2(e+1)).
```

In particular one wrong read takes q to q+3 extra arcs (plus at most s for erasures), and for fixed e the total is log₂ R + e log₂ log₂ R + s + O_e(1). For R=13 and one error this is between 7 and 10 adaptive arcs versus 20 fixed arcs under the source's capacity hypothesis. The bound is for a rotation fiber with promised exact baseline reads, not an algorithm for a physical Mondrian tiling. It differs from the older hidden-merger reading budget: a rotation arc can query a balanced interval of many candidates, not solely a test at one scale.

## Proof

**Lower bound.** Erase the first s reads. A decision tree with q' subsequent binary reads can be padded to depth q'. For each true state, each set of at most e flip times gives a distinct transcript, also for adaptive questions because the transcript and state determine the flip times. Distinct true states need disjoint transcripts. This gives the stated sphere bound.

**Weight.** Fix a linearization of the circle once; it suffices to query prefixes. After the current prefix of replies, a state i with a_i remaining errors (discard it when negative) has weight `V(r,a_i)=sum_(j=0)^a_i binom(r,j)` when r binary steps remain. The sum of its two child weights is V(r,a_i) by Pascal's relation. Moving it from the predicted-no to the predicted-yes side of a query changes the yes child's weight by `binom(r-1,a_i)`. Thus as a prefix grows from empty to full, the yes weight passes the midpoint W_r/2 in increments no larger than `D_r=max_(0≤a≤e) binom(r−1,a)`. Choose the closest prefix: either child then has weight at most `W_r/2+D_r/2`. If the predicted response is constant on all viable states, use that response without reading a physical arc, and still decrement r. If a real answer is erased, reread the same *partition* using a fresh physical arc and do not decrement r until a bit arrives.

Start with r=q and W_q≤2^q. After these steps:

```
W_0 ≤ 1 + sum_(r=1)^q D_r/2^r
    ≤ 1 + sum_(a=0)^e sum_(r=1)^q binom(r−1,a)/2^r
    < e+2.
```

The infinite inner sum is 1 for each a, by the binomial series at 1/2. At r=0 every viable state has weight one, and at most e+1 states remain. Use ordinary binary search on them with each queried prefix decided by majority of its first 2e+1 nonerased answers, counting earlier answers to that prefix. This needs at most the displayed additive term, plus the total s erased reads.

**Distinct reads.** A prefix with 2e+1 prior nonerased answers no longer splits the viable states: everyone on the minority side would already require more than e errors. So neither the balancing stage nor its majority cleanup uses more than 2e+1 distinct nonerased observations of any partition. The total erased reads are at most s. Different nontrivial prefixes from the fixed linearization use different pairs of transition chunks, so the physical banks for these prefixes are disjoint. This is where the rotational marking enters the abstract weighted-search argument.

## Replay

The following check covers 28,086 combinations of fiber size through 65, hidden rotation and location of the single wrong response (including none). It checks the q+3 cap and enforces three available physical copies per prefix, without erasures.

```js
const V=(r,j)=>j<0?0:j===0?1:r+1;
let tested=0,worst=0;
for(let R=2;R<=65;R++){
 let q=0;while(2**q<R*(q+1))q++;
 for(let hidden=0;hidden<R;hidden++)for(let lie=-1;lie<q+3;lie++){
  let err=Array(R).fill(0),used=new Map(),reads=0;
  const ask=k=>{
   if(k<=0||k>=R)throw Error('not physical');
   const t=used.get(k)||[];if(t.length===3)throw Error('reread');
   let answer=Number(hidden<k);if(reads++===lie)answer^=1;
   t.push(answer);used.set(k,t);
   err=err.map((e,i)=>e+(Number(i<k)!==answer));
  };
  for(let r=q;r>0;r--){
   let A=0,B=0;
   for(let i=0;i<R;i++)if(err[i]<=1){A+=V(r-1,-err[i]);B+=V(r-1,1-err[i]);}
   let k=0,best=Math.abs(2*A-B-A),Y=A;
   for(let t=1;t<=R;t++){
    const e=err[t-1];if(e<=1)Y+=V(r-1,1-e)-V(r-1,-e);
    if(Math.abs(2*Y-A-B)<best){k=t;best=Math.abs(2*Y-A-B);}
   }
   const possible=err.map((e,i)=>e<=1?i:-1).filter(i=>i>=0);
   if(possible.length===1)break;
   if(possible[0]<k&&possible.at(-1)>=k)ask(k);
  }
  let possible=err.map((e,i)=>e<=1?i:-1).filter(i=>i>=0);
  if(possible.length>2)throw Error('too many final candidates');
  if(possible.length===2){
   const k=possible[1];while((used.get(k)||[]).length<3)ask(k);
   possible=err.map((e,i)=>e<=1?i:-1).filter(i=>i>=0);
  }
  if(possible.length!==1||possible[0]!==hidden||reads>q+3)throw Error('decoder');
  tested++;worst=Math.max(worst,reads-q);
 }
}
console.log([tested,worst]);
```
