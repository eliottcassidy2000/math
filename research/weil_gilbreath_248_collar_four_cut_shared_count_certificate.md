# One shared collar certificate for 35 actual near-cut checks

Use [the two-parent mixed-collar test](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) and [the guard around the 248-gap frontier](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md). At depth 172 index offsets by the ending rank relative to prime 191,913,031. For each start offset 40 through 46 and width 18 through 22, independently permit every 0 or 4 to switch to the other magnitude, with all other heights frozen. For comparisons between overlapping windows, the same raw position has the same switch value. These completions are not prime windows; the unswitched row is independently regenerated from consecutive primes.

Let a,b,c record switches at the named offsets 44,48,50 from their actual heights. Compute the two parents from windows one site shorter, then the child. The **complete cap-four verdict** on all 35 children is:
```
width \ start   40 41 42 43 44 45 46
18               .  .  .  M  .  .  .
19               .  .  S  S  .  .  .
20               .  S  .  S  .  .  .
21               S  S  S  S  .  .  .
22               .  .  .  S  .  .  .
```
A dot is always safe; S breaches iff a=b=c=0; M breaches iff b=0 when c=0 or a=0 when c=1. There are no new controlling bits in these actual neighboring windows. The replay checks all 87,808 capped completions counted separately across the 35 windows.

**Slide test.** At width 19, moving the start from 43 to 42 swaps the parent roles but preserves the same three heights and verdict: the pairs in order of decreasing child are (10,2),(6,2),(2,2) at 43 and (2,10),(2,6),(2,2) at 42. Moving to 44 makes the verdict unconditionally safe. At width 20 starting at 42, both parents are **equal on every joint completion**, taking shared values 8,4,0. Their child is always zero. Independent separate summaries of their possible heights would instead allow a spurious 8. This is a case where retaining the shared bit correlation saves a check, not a case for stronger independent parent caps.

**Exact shared read prices.** Three fixed XORs suffice for all 35 decisions, and adaptive XORs need three in the worst case already for S: its unsafe set on the three variables is a singleton, so an affine accepting leaf needs rank three. For **unweighted integer subset counts** of the switch flags, two fixed reads suffice: either (a+b,a+c) or (a+b,b+c). For the former, a+b=0 forces M true, a+b=2 forces M false. When a+b=1, M holds iff a+c=1. S is true just when both counts vanish. No single subset count suffices: M depends on all three flags, so one would have to count all three, and equal weight-one inputs can give different M verdicts. These are subset counts on the named switches, not counts on whole unmarked contiguous intervals: including unseen switch sites changes the observer.

This addresses moving the cut on this finite guarded collar, not arbitrary right continuations (which require [a larger marked state](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md)). The [winner-forest atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-full-cone-obstruction-winner-forest.md) distinguishes common input ancestry from disjoint cones; the [branch-forgetting card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-forgetting-apex-union-tag-reuse.md) allows apex-set union only when cross combinations are genuinely permitted; and the [unsafe-subspace certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/23814e0d7dac0fe4c1b88c6a191bf1c7571f37fa/abstract-concepts/unsafe-subspace-sharp-noisy-certificate.md) requires independent completions, which we do not invoke for these overlapping parents. No cap or uniform gap bound on later prime rows follows.

## Replay

```js
const {charts}=(function(){
const L=191907001,U=191916001,P=[];for(let x=L;x<=U;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)P.push(x);}
const anchor=P.indexOf(191913031);let z=P.slice();function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}for(let i=0;i<172;i++)z=fold(z);
const apex=x=>{while(x.length>1)x=fold(x);return x[0];};
const charts=[];
for(let w=18;w<=22;w++)for(let off=40;off<=46;off++){
const B=z.slice(anchor+off-172,anchor+off-172+w),I=B.flatMap((x,i)=>x===0||x===4?[i]:[]), out=[];
for(let m=0;m<2**I.length;m++){const a=B.slice();I.forEach((i,j)=>{if(m>>j&1)a[i]=4-a[i];});const b=apex(a.slice(0,-1)),c=apex(a.slice(1));out.push([b,c,Math.abs(b-c)]);}
const act=[];for(let i=0;i<I.length;i++)if(out.some((p,m)=>(p[2]>4)!==(out[m^(1<<i)][2]>4)))act.push(off+I[i]);
const cases=new Map;for(let m=0;m<out.length;m++){let ht=out[m],key=ht.join();if(!cases.has(key))cases.set(key,{ht,m,I:I.filter((_,j)=>m>>j&1).map(i=>off+i),n:0});cases.get(key).n++;}
charts.push({w,off,B,I:I.map(i=>off+i),act,cases:[...cases.values()],out});
}
return {charts};
})();
let count=0;
for(const d of charts){
 const J=[44,48,50].map(i=>d.I.indexOf(i));
 const M=d.w===18&&d.off===43;
 const S=(d.w===19&&(d.off===42||d.off===43)) || (d.w===20&&(d.off===41||d.off===43)) ||
         (d.w===21&&d.off<=43) || (d.w===22&&d.off===43);
 d.out.forEach(([l,r,v],bits)=>{
   const [a,b,c]=J.map(j=>j<0?0:bits>>j&1);
   const expected=M?(c?!a:!b):S?!(a||b||c):false;
   if((v>4)!==expected)throw Error([d.w,d.off,l,r,v,a,b,c]);
   if(d.w===20&&d.off===42&&l!==r)throw Error('shared identity');
   count++;
 });
}
if(count!==87808)throw Error(count);
console.log(count);
```
