# Feedback saves erased span reads, but not lie-only reads in the critical actual fiber

The [batch tradeoff](./gilbreath-cap14-span-tag-versus-fresh-read-overhead.md) fixes all fresh second-bit sites before seeing answers. If feedback is allowed, the exact tradeoff depends separately on t and e, not just D=2t+e+1. We keep the same cap-14, width≥5 translated prime setting and zero trusted span symbols beyond a constant tag.

For D≤5 the sharp number of fresh reads with no informative span tag is:
```
D   (lies, erasures)     adaptive     simultaneous
1       (0,0)               2              2
2       (0,1)               3              3
3       (0,2)               4              5
3       (1,0)               5              5
4       (0,3)               5              6
4       (1,1)               6              6
5       (0,4)               6              8
5       (1,2)               7              8
5       (2,0)               8              8
```
A two-symbol span tag already suffices with D reads. Thus for Q≥D and D≤5 the lower tag cost stays two until the corresponding adaptive threshold and drops to one there. For D≥6, no amount of feedback or extra fresh cells beats the previous tag alphabet sizes 2,3,4,5 on ranges 6,7–8,9–12,≥13: the lower certificates are actual prime pairs whose *whole* cone has distance below the demand. The no-fresh case remains five.

## The actual critical triple and an exact game recurrence

As in the batch proof, every fiber at widths at least five is either a pair, a triple having at most two labels with five common separating cells, or the unique three-label fiber occurring at the actual starts 18041, 6323, 426383. For D≤5 all fibers except this last one cost at most D, even without feedback. Its three isolation classes have six, three, and three physical cells. Cells where all three agree can be ignored: their always-honest common reply is a valid adversarial branch and supplies no information. Every other cell is a query “is it word i?” up to a known complement. Each physical cell is spent when attempted, including an erased attempt.

In the recurrence retain counts c for unused isolation classes, a_j for the remaining lies compatible with each word (−1 excludes it), and e for remaining flagged erasures. Stop when at most one candidate remains. For the i-isolation query, after decreasing c_i, an answer 0 spends one lie from i; answer 1 spends one from the other candidates; an erased read leaves the candidate allowances unchanged and decreases e. Take one plus the maximum of the possible child values, minimized over nonempty classes. This is exact by backward induction on Σc_i. No assumption of independent answers or adaptive re-use is made. On the three actual candidates this same recurrence supplies the lower bound.

```js
function solve(t,e,cap=[6,3,3]){
 const memo=new Map();
 function f(c,a,e){
  if(a.filter(x=>x>=0).length<=1)return 0;
  const key=c+"/"+a+"/"+e;if(memo.has(key))return memo.get(key);
  let best=Infinity;
  for(let i=0;i<3;i++)if(c[i]){
   const nc=c.slice();nc[i]--;
   let d0=a.map((v,j)=>j===i?v-1:v),d1=a.map((v,j)=>j===i?v:v-1);
   const norm=z=>z.map(x=>Math.max(-1,x));
   let q=1+Math.max(f(nc,norm(d0),e),f(nc,norm(d1),e),e?f(nc,a,e-1):0);
   best=Math.min(best,q);
  }
  memo.set(key,best);return best;
 }
 return f(cap,[t,t,t],e);
}
for(let d=1;d<=5;d++)for(let t=0;2*t<d;t++){
  let e=d-1-2*t;
  console.log(d,t,e,solve(t,e));
}
```
The ordinary triangle of three labels with capacities (6,3,3) is what creates the gap: the feedback values at D=5 are 6,7,8 as lies replace pairs of erasures. It is not enough to know only the usual distance threshold. The calculation is for translated actual prime words under a fixed cap, not the left boundary at prime 2.
