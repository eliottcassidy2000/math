# Restarting an expired Gilbreath guard: nine least one-prime repairs

For the [fixed minimum-wheel expiration](https://github.com/eliottcassidy2000/math/blob/ddd5299a9a2798837c2b3b91a19ca9c94bbd1f80/research/littlewood-gilbreath-optimal-guard-fixed-wheel-expiration.md), freeze the existing prime residues. The half-gap-3 prefix ends at 66, and its minimum wheel M=223092870 with phase 123245137 has 48 consecutive cold appends, ending at offset 364. The next forced candidate 366 fills the missing class mod 31. Ask for the cheapest **single additional prime**, not the globally cheapest wheel after rearranging the old phase.

## Exact repair rule

If b is the first forbidden next candidate, a single new guard q must block b; leaving it unblocked would make it the forced next mark. Thus its forbidden offset residue must be b mod q. It can be used iff no earlier marked offset has that residue. The least offending prime at b always works: b has filled its missing class, so that class is absent from the old marks. Previously guarded interlopers remain guarded, and the Chinese remainder theorem preserves the old phase. One purchase need not guarantee a new mark in general. If strict progress is needed, choose a sufficiently large offset that is unblocked on the old phase and that repeats an old marked residue modulo every unused prime at most the new number of marks. Such offsets exist by CRT. Then guard each skipped unblocked offset with a distinct new prime larger than the entire extended span. This gives nested admissible finite packets, not an ordinary start satisfying all nested requirements or an infinite actual prime block.

At offset 366 the only smaller unused prime, 29, is prohibited by the already marked offset 192, since 366−192=6·29. Thus 31 is the cheapest repair, and it buys exactly two more cold appends (ending at 376). This first purchase has the same lifetime as *any* legal one-prime purchase: every such prime is >=31, so it blocks 366 but cannot affect any subsequent unblocked offset through 382, whose distance from 366 is at most 16. The forced offset 382 then fills mod 29.

## Iterated greedy continuation

| Repair prime | Blocked offset | Added cold columns | Last marked offset | Next failing offset |
|---:|---:|---:|---:|---:|
| 31 | 366 | 2 | 376 | 382 |
| 29 | 382 | 3 | 400 | 402 |
| 37 | 402 | 34 | 652 | 654 |
| 43 | 654 | 4 | 682 | 684 |
| 53 | 684 | 5 | 712 | 714 |
| 41 | 714 | 2 | 736 | 742 |
| 47 | 742 | 60 | 1200 | 1204 |
| 61 | 1204 | 3 | 1236 | 1240 |
| 67 | 1240 | 8 | 1314 | 1330 |

Thus nine nested purchases take the same half-gap-3 prefix to **169 cold appends in total**. Both newly exposed apices (marks at columns 0 and 3) remain binary; the originally attained first depth and height remain unchanged. The complete table concerns admissible words, not observed primes or optimal purchases when allowed to replace existing guards.

## Exact replay

```js
const assert=x=>{if(!x)throw Error("audit")};
const prime=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;};
const apex=w=>{while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0];};
const phase=123245137;
const P=[2,3,5,7,11,13,17,19,23].map(p=>[p,(p-phase%p)%p]);
const B=[0,4,10,12,22,30,36,42,46,60,66];
const want=[
 [0,364,366,31,31],[2,376,382,29,29],[3,400,402,37,37],
 [34,652,654,43,43],[4,682,684,53,53],[5,712,714,41,41],
 [2,736,742,47,47],[60,1200,1204,61,61],[3,1236,1240,67,67],
 [8,1314,1330,71,71]];
let count=0;
for(let stage=0;stage<want.length;stage++){
 const prior=count;
 for(let b=B.at(-1)+2;;b+=2){
  if(P.some(([p,s])=>b%p===s))continue;
  let bad=0;
  for(let p=2;p<=B.length+1;p++)if(prime(p)&&new Set([...B.map(x=>x%p),b%p]).size===p){bad=p;break;}
  if(!bad){
   B.push(b); count++;
   const w=B.slice(1).map((x,i)=>(x-B[i])/2);
   assert(apex(w)<=1&&apex(w.slice(3))<=1);
   continue;
  }
  let q=2;
  for(;q<=bad;q++)if(prime(q)&&!P.some(([p])=>p===q)&&B.every(x=>(x-b)%q!==0))break;
  assert(q<=bad);
  assert(String([stage===0?count-prior-48:count-prior,B.at(-1),b,bad,q])===String(want[stage]));
  if(stage+1<want.length)P.push([q,b%q]);
  break;
 }
}
assert(count===169);
```
