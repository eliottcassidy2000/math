# The cancelling one-hot doublet stays binary through five collar gaps

Start with [Fermat's only overlapping cap-nine one-hot extremal pair](https://github.com/eliottcassidy2000/math/commit/a19d41cd7561d267338c883c5dd5a13903989e50), the 31-gap word C in the code (and its reverse). At depth 29 it gives two adjacent height-2 cells and at depth 30 their join is zero. The [marked cap-two atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-decimated-cap-two-veto.md) motivates retaining both outgoing comparisons rather than treating their common zero as the full interface.

**Exact collar result.** Without imposing a hot quota on the new letters, *every* fully admissible extension by one through five cap-nine gaps, distributed arbitrarily on the two ends, has apex at most 1. At six additional gaps (depth 36) the first failures are the fifteen literal marked completions printed by the replay. Every failure puts all six new gaps on the same side (left for C, right for its reverse), has apex exactly 2, and requires at least three new hot sites. The collar `221885` attains that minimum. Thus the original shared hot site is not on its own enough to escape cancellation by depth 36; the first escape requires an asymmetric multi-hot flank.

For clarity, an extension by one slot at both ends is especially simple. For C the only admissible endpoint digits are (4,4) and (5,4); the depth-30 rows are respectively (1,0,1) and (0,0,1). So not only the shared child, but the two outward children as well, are binary. A bad apex in a future larger window would need a nonbinary ancestor outside this immediate region.

The audit indexes the position of the *same marked core* to avoid merging placements. Offset admissibility is hereditary, since subword offsets form a translated subset. This makes extension over all left/right choices exhaustive with safe pruning. Largest word has 37 gaps, hence at most 38 offsets; odd primes through 37 are all possible vetoes. Reversal supplies the other core without a new search. These words are not claimed to occur in consecutive primes, and this does not imply a universal prime-3 edge bound.

```js
const core="2223212202221231012321922122322";
const primes=[3,5,7,11,13,17,19,23,29,31,37];
function read(w){
 let a=[...w].map(Number),s=[0];
 for(const g of a)s.push(s.at(-1)+g+1);
 if(primes.some(p=>new Set(s.map(x=>x%p)).size===p))return -1;
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 return a[0];
}
let A=[[core,0]],counts=[];
for(let k=1;k<=6;k++){
 const B=new Map();
 for(const [w,l] of A)for(const g of "0123456789")for(let side=0;side<2;side++){
  const x=side?g+w:w+g, i=l+side, a=read(x);
  if(a>=0)B.set(x+"/"+i,[x,i,a]);
 }
 A=[...B.values()];
 counts.push([A.length,A.filter(x=>x[2]>=2).length]);
}
const bad=A.filter(x=>x[2]>=2);
if(JSON.stringify(counts)!=="[[3,0],[10,0],[39,0],[162,0],[625,0],[2340,15]]"||
 bad.some(([x,i,h])=>i!==6||h!==2)||read("221885"+core)!==2||
 Math.min(...bad.map(([w])=>[...w.slice(0,6)].filter(x=>x>=4).length))!==3)
 throw Error("collar census");
console.log({counts,bad:bad.map(x=>x[0].slice(0,6))});
```
