# Sharp physical length budgets for width-thirteen Gilbreath pools

Start with the [three-anchor pool distance law](https://github.com/eliottcassidy2000/math/blob/bd62b6cb599ffba088b822c8b9a00aba75874f6f/research/gilbreath-width-thirteen-optimal-pooled-gap-read-fault-law.md). Charge one unit for each hidden gap participating in a physical read. A pool and its complement are one sensor; use the cheaper realization, provided it is a permitted read. For interval-only hardware the complement of an interior interval need not be an interval. Cost is a number of gap participations, not the actual difference between prime values.

For arbitrary unweighted pools there is a bank optimizing **both** the number of sensors and the total physical charge at every attainable distance:

| Required distance | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Fewest reads | 1 | 2 | 4 | 5 | 7 | 8 | 11 | 14 |
| Minimum charge | 1 | 3 | 6 | 9 | 12 | 15 | 18 | 24 |
| Banks attaining both | 1 | 1 | 6 | 8 | 12 | 1 | 1 | 1 |

For contiguous intervals the corresponding (number, charge, multiplicity) table is **(1,1,1), (3,4,2), (5,7,1), (7,12,1)** at distances one through four. No interval bank reaches distance five. So one arbitrary wrong report costs 6 gap participations, or 7 if each physical read must be consecutive. One wrong and one erased report costs 9 versus 12. These are report faults, not shared underlying measurement faults.

The arbitrary charge lower bound has a short explanation. Canonicalize to exclude gap 9 and count how many of the three critical anchors 5,7,8 each pool sees. Total anchor incidence must be at least 3d for distance d. Every pool has incidence at most its charge, except the physical singleton {9}, which sees all three anchors, and the physical double {6,9}, which also sees all three. Together they save at most three units. Thus charge is at least 3d−3 for d≥2, sharp through seven; distance eight forces every useful pool and costs 24. Geometrically a contiguous sum is an endpoint chord on the chain of five gaps. Identifying its bounding endpoints after the trusted total is supplied gives five effective endpoint positions, but a complement crossing the cut is not a legal interior interval.

## Exact census of the optimum designs

Encode a canonical pool by the nonzero four-bit mask on slots 5–8. The exact inherited distance is the least coverage of the bits 1,4,8. Enumerate every physical bank; a pair below is current best charge and its multiplicity, for a fixed read count. Keep a pair only when the charge improves on every lower read count.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const U=Array.from({length:15},(_,i)=>[i+1,Math.min(pop(i+1),5-pop(i+1))]);
const I=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)
 I.push([((1<<(j+1))-1)^((1<<i)-1),i===0?Math.min(j+1,4-j):j-i+1]);
function frontier(T){
 const Q=Array.from({length:9},()=>new Map());
 for(let S=0;S<1<<T.length;S++){
  let A=[0,0,0],c=0,n=0;
  for(let j=0;j<T.length;j++)if(S>>j&1){
   const [m,w]=T[j];[1,4,8].forEach((b,k)=>A[k]+=!!(m&b));c+=w;n++;
  }
  for(let d=1;d<=Math.min(...A);d++){
   const p=Q[d].get(n);if(!p||p[0]>c)Q[d].set(n,[c,1]);else if(p[0]===c)p[1]++;
  }
 }
 return Q.slice(1).map(M=>{let best=Infinity;
  return [...M].sort((a,b)=>a[0]-b[0]).flatMap(([n,[c,k]])=>c<best?(best=c,[[n,c,k]]):[]);
 });
}
if(JSON.stringify([frontier(U),frontier(I)])!=="[[[[1,1,1]],[[2,3,1]],[[4,6,6]],[[5,9,8]],[[7,12,12]],[[8,15,1]],[[11,18,1]],[[14,24,1]]],[[[1,1,1]],[[3,4,2]],[[5,7,1]],[[7,12,1]],[],[],[],[]]]")throw Error('frontier');
```
