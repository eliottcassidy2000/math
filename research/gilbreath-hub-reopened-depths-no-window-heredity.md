# Reopened hub banks do not pass their own shorter windows

The [eight-return re-entry](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md) and [nine- and ten-return witnesses](https://github.com/eliottcassidy2000/math/blob/614e70847ffc6ee40421b4c46546fd664b4c7ec3/research/heraclitus-gilbreath-hub-admissibility-reopens-at-eight.md) extend to exact counts and strong nonheredity:

| Longer bank | Exact joint tuples | Shorter length | Counts passing the shorter bank, in window order |
|---:|---:|---:|---|
| 8 | 2,436,627,360,422 | 4 | 0; 2,860,331,760; 3,891,168,684; 0; 0 |
| 8 | 2,436,627,360,422 | 5 | 0; 28,027,296; 51,504,000; 0 |
| 9 | **6,151,258,763,816** | 8 | **0; 0** |
| 10 | **493,196,637,016** | 9 | **0; 0** |

In each of the first two rows, the two positive window sets are disjoint. In particular no nine-return survivor has any eight-return survivor as a consecutive window. No ten-return survivor contains a nine-return survivor either. This extends the [five-to-four nonheredity](https://github.com/eliottcassidy2000/math/blob/37267a30c90a6b304627172dd178706790b87877/research/gilbreath-hub-depth-specific-banks-failure-of-window-heredity.md), but contrary to total nonheredity some strictly interior windows of the eight-return survivors do survive restored tests.

## One-prime certificates for the new adjacent failures

- Nine to eight: **251** alone rules out both shorter windows of every nine-return survivor.
- Ten to nine: **349** alone rules out every prefix; **269** alone rules out every suffix. The opposite single-prime tests leave 121,845,645,824 suffixes for 349 and 279,200,121,336 prefixes for 269.

These primes are individually permissible at the shorter depth but not at the longer one. With a fixed bank, truncation still preserves avoidance: the phase is shifted by 60,060 per skipped return. The obstruction comes entirely from *restoring* omitted tests, not from truncating the physical word. The count is an exact sieve count, not a prime-run assertion.

## Exact replay by embedding the window

Use the [same reduced diagram constructor](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md) and offset order. Add A, idx, node to the returned object of solve. The optional optimization of breaking the phase OR when pstate first becomes 1 leaves the diagram unchanged. No explicit enumeration of the trillions of accepted words is used. A shorter root embeds by shifting its coordinate indexes by five times the window start, because there are five physical choice blocks per return. Applying AND with the longer bank counts the intersection, and OR over embedded shorter roots tests whether any window passes.

```js
const cache=new Map, get=n=>{if(!cache.has(n))cache.set(n,solve(n));return cache.get(n);};
function window(m,n,start,p=null){
 const B=get(m), S=get(n), memo=new Map;
 function graft(i){
  if(i<2)return i;
  if(!memo.has(i))memo.set(i,B.node(S.idx[i]+5*start,S.A[i].map(graft)));
  return memo.get(i);
 }
 return graft(p===null?S.state:S.roots.find(x=>x[0]===p)[1]);
}
function intersect(B,a,b){B.clear();return B.apply(a,b,true);}
function join(B,a,b){B.clear();return B.apply(a,b,false);}
for(const [m,n,counts] of [
 [8,4,[0n,2860331760n,3891168684n,0n,0n]],
 [8,5,[0n,28027296n,51504000n,0n]],
 [9,8,[0n,0n]],[10,9,[0n,0n]]]){
 const B=get(m), roots=counts.map((_,s)=>window(m,n,s));
 const totals=roots.map(r=>B.count(intersect(B,B.state,r)));
 if(totals.some((v,i)=>v!==counts[i]))throw Error('counts');
 const union=roots.reduce((z,r)=>join(B,z,r),0);
 if(B.count(intersect(B,B.state,union))!==counts.reduce((x,y)=>x+y,0n))
   throw Error('overlap');
}
if(get(9).val!=='6151258763816'||get(10).val!=='493196637016')throw Error('totals');
for(const [m,n,s,p,want] of [
 [9,8,0,251,0n],[9,8,1,251,0n],
 [10,9,0,349,0n],[10,9,1,269,0n],
 [10,9,0,269,279200121336n],[10,9,1,349,121845645824n]]){
 const B=get(m);
 if(B.roots.some(x=>x[0]===p)||B.count(intersect(B,B.state,window(m,n,s,p)))!==want)
   throw Error('prime witness');
}
```
