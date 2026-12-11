# Rank-preserving compression counts every matching join

This extends [Fermat's ternary projection count](https://github.com/eliottcassidy2000/math/commit/e990013967587de64a96ee4b4449a18686ee4eda) in the matching-only local model, including the two inactive-trace boundaries. It does not eliminate the full six-active-column branch from [Nemenyi's certificate](https://github.com/eliottcassidy2000/math/commit/901da99f8c680f7900fc15b0fcdfeaeb83722a50).

Fix t disjoint witness edges and one inactive trace I. Write B⊆{L,R,blank}ᵗ for the witness-free rows in this trace containing no full edge. Allow a union of **any nonempty subfamily of B**, followed by filling every edge in a nonempty set of coordinates. The masks with exactly the coordinates outside K full (K a proper subset of [t]) are indexed by

    Cl_compatible(P_K B),

the partial assignments obtainable by unions that never contain opposite signs at a surviving coordinate. Necessity holds because a conflict fills a pair, and sufficiency holds because any compatible projected union can be lifted to chosen rows, then all omitted coordinates are filled. This examines the complete local join closure of this form, not just unions with individual members of B.

## Reverse the order of the empty symbol

Require every row of B to have at least k nonblank entries. In each coordinate compress its fibers in the order **L<R<blank**, so replacing a symbol by a lower one never removes an occupied endpoint. This preserves all per-row rank floors. The standard nested-fibers projection argument gives |P_K B'|≤|P_K B| for every K after compression to a downset B'. Each projection of that downset is itself a downset. The compatible union of any two projected points is their coordinatewise minimum in this order and so is already present.

Hence the minimum over banks of given size and rank floor of the entire compatible-closure cost is attained by a downset and equals the minimum plain projection cost over these same allowed downsets. The observation includes closure within B itself: compatible unions that fill *no* edges stay in a minimizing B'. The objective on B' is the sum over its points of 2^(number of L symbols)−1, with L used for the order minimum, not as a synonym for an empty pair.

## The inactive boundaries give exact weights

- **Proper nonempty inactive trace:** all the forced masks in these bins are outside the baseline. The only possible cheap mask is the all-pairs-full mask in the K=∅ bin if exactly one inactive coordinate is omitted. Thus the incidence charge per witness is twice the closure count minus this fixed cheap contribution.
- **Full inactive trace, with at least one inactive coordinate:** the all-pairs-full mask is baseline, so drop the K=∅ bin. Cheap masks are exactly those in the one-coordinate bins whose surviving symbol is L or R. Each one-coordinate projection's count of L/R cannot decrease under compression (the retained projection size there is unchanged by other-coordinate compressions, and initial segments maximize this count). Compatibility never enlarges a one-coordinate projection. Thus the same downset compression also minimizes the exact weighted incidence objective 2(C−1)−c for a nonempty B, with c the cheap count. This handles full inactive traces directly, without treating all their joins as double costs.
- **Empty inactive trace with three witness edges and projected rank floor three:** every row in B has three occupied endpoints, so only L/R occur. Every nonempty proper K gives a surviving occupied endpoint, so it is not a baseline edge union; the K=∅ bin is baseline and is dropped. If at least two exterior coordinates are inactive, all these remaining masks are expensive. In particular eight independent rows force 18 such masks and 36 incidences per witness.

The 980-downset replay gives exact local minima. With three pairs and rank floor k=2, at b=17 the minimal unweighted charge is 32, versus 30 if the rank floor is discarded; at b=18 it is 33 versus 30. At b=9 in a full inactive trace (where k=0 is allowed), the sharp weighted incidence relaxation is 36 per witness. The minima are for local masks only: witness degree caps and interactions among distinct inactive traces can impose additional costs.

```js
const C=[...Array(27)].map((_,i)=>[i%3,(i/3|0)%3,i/9|0])
 .sort((a,b)=>a.reduce((x,y)=>x+y)-b.reduce((x,y)=>x+y));
const id=new Map(C.map((x,i)=>[x.join(),i]));
const zip=(v,val)=>v.reduce((a,x,i)=>x===val?a|(1<<i):a,0);
const wt=C.map(x=>2**x.filter(y=>y===0).length-1);
const need=C.map(v=>v.reduce((a,x,i)=>{if(x){let u=v.slice();u[i]--;a|=1<<id.get(u.join())}return a},0));
const cheap=C.map(v=>v.filter(x=>x!==0).length<=1&&v.every(x=>x<2)?
 (v.every(x=>x===0)?3:1):0);
const best=Array.from({length:4},()=>Array(28).fill(Infinity)),full=Array(28).fill(Infinity);
let num=0;
function go(i,S,n,w,k,c){
 if(i===27){num++;for(let j=0;j<=k;j++)best[j][n]=Math.min(best[j][n],w);
 full[n]=Math.min(full[n],2*w-c-(n?2:0));return;}
 go(i+1,S,n,w,k,c);
 if((S&need[i])===need[i])go(i+1,S|1<<i,n+1,w+wt[i],Math.min(k,3-pop(zip(C[i],2))),c+cheap[i]);
}
function pop(x){let a=0;while(x){a++;x&=x-1;}return a;}
go(0,0,0,0,3,0);
console.log({num,best,full});
```
