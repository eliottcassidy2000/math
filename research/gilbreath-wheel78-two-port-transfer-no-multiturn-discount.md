# Two ports price every number of turns on the 78-gap wheel

The [marked one-turn frontier](https://github.com/eliottcassidy2000/math/blob/bee78f684c2f901f9f4372eb268f578345fc9118/research/gilbreath-wheel78-marked-one-turn-exact-gap-price-frontier.md) leaves open whether several wheel turns can get a discount. They cannot. On the normalized 5005-wheel with jumps {1,2,13}, the exact Pareto frontier for t turns is
```
314t ≤ K ≤ 316t :  L = 848t − 7(K−314t)
316t ≤ K ≤ 352t :  L = 2730t − 6K.
```
Here K counts raw gaps of 78 and L counts all gaps. All integer points are achievable with the original marked start and first 6. This is a statement about closed wheel words, not the prime wall.

## The two-port calculation

At the cut 38|39 mod 5005, the only legal crossing edges are 34→47 and 38→51, both jump 13. To verify the cut, examine the three jump sizes and the possible sources 26,…,38. The two landing ports are A=47 and B=51. An arbitrary closed walk with total advancement t·5005 can be split at its t crossings of the periodically translated cut; a segment runs from port u to port v+5005 and must end with that port's prescribed 13-jump. The edge segment is monotone within one period, so its costs are a finite DAG recurrence.

Write B(k) for the original one-turn frontier: 848,841,834 at k=314,315,316, and 2730−6k thereafter through 352. Let A(k) equal B(k)+1 at 315,316 and B(k) thereafter, with no entry at 314. The exact nondominated transition tables from the DAG are:
```
from/to     A             B
A           A(k)         A(k)+2
B           B(k)−2       B(k)
```
No transition has k<314. Any entries above 352 are dominated by the appropriate 352 entry. This calculation keeps the named landing, not merely a feasible cycle. In particular switching A→B adds two steps and switching B→A can remove two, but a closed path must pay the first change as often as it collects the second.

Formally each segment costs at least B(k)+φ(v)−φ(u) for φ(A)=0, φ(B)=2, after capping k at 352 to discard dominated counts. The potentials telescope on a closed walk. Convexity of the two linear pieces of B yields the stated lower bound, and discarding excess counts cannot improve it because B is decreasing. For attainment choose the integer counts on the corresponding piece of B and concatenate the marked one-turn returns at residue 1 from the cited result. This also realizes every integer total K on either piece. Equivalently any best weighted mean with nonnegative price for a long jump is already attained by a one-turn cycle at B; adding more turns creates no new slope.

## Small standalone replay for the four port tables
```js
const M=5005,A=[1,2,13],C=[47,51],H=9999,K=400;
const ok=x=>[5,7,11,13].every(p=>x%p!==0);
let crossing=[];
for(let u=26;u<=38;u++)for(const a of A)
 if(u+a>38&&ok(u)&&ok(u+a))crossing.push([u,u+a]);
if(crossing.map(x=>x.join()).join(";")!=="34,47;38,51")throw Error(crossing);
for(let si=0;si<2;si++){
 const s=C[si];
 const D=Array.from({length:M+20},()=>new Int16Array(K+1).fill(H));D[0][0]=0;
 for(let i=0;i<M+5;i++)for(const a of A){
  const j=i+a,f=+(a===13);if(j>M+5||!ok(s+j))continue;
  for(let k=0;k<=K-f;k++)if(D[i][k]+1<D[j][k+f])D[j][k+f]=D[i][k]+1;
 }
 for(let vi=0;vi<2;vi++){
  const last=D[C[vi]+M-13-s],bonus=2*(vi-si);let best=H;
  for(let k=1;k<=K;k++){
   const v=last[k-1]+1;
   if(v>=best)continue;
   const lo=si===0?315:314;
   const target=(k<=316?848-7*(k-314):2730-6*k)+(si===0&&k<=316?1:0)+bonus;
   if(k<lo||k>352||v!==target)throw Error([si,vi,k,v,target]);
   best=v;
  }
  if(best!==618+bonus)throw Error("endpoint");
 }
}
```
The terminal source before the prescribed last jump is always on the near side of the next cut, so the DAG cannot sneak into another turn. This finite two-port picture is a separate carrier from the [absolute-shtuka marked winding clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02a310bf9ae65e05bbde5322dc894d24ccd97099/notes/marked-winding-saturation-versus-quadratic-repair-length.md), but in both cases a scalar circulation count is not a substitute for the actual connection between ports.
