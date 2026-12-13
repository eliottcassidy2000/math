# One shared swap of slack reconnects two chronology centers

The [shared-center weighted chronology theorem](https://github.com/eliottcassidy2000/math/blob/d2e4d50130d46027c916e3210711385167caaf97/research/gilbreath_chronology_weighted_shared_gate_erdos_20261213.md) exhibited a hole in the intersection of two radius-one balls about different orders. This does not happen for two unit-cost centers once the radii sum to **one more** than the distance between them. Exactly at equality one cannot apply the ordinary endpoint solver, but no more than a single parity rung can be missing between successive attainable heights.

Fix the hot-driver order and the number R of unit ticks. Encode a schedule by the weakly increasing list y_i of the number of units preceding driver i. A single adjacent unit–hot exchange changes one coordinate by one. Let s,t be two allowed reference schedules, D=Σ_i|s_i−t_i|, and take integer upper budgets r,q≥0 about them.

- If r+q<D the intersection is empty.
- If r+q>D it is connected by adjacent exchanges. The attainable terminal values form a gapless parity shelf.
- If r+q=D it is always connected by *pairs* of exchanges, though the intermediate schedule may violate one budget. Consecutive attainable terminal values differ by at most four, and need not differ by two.

The underlying connectivity is true in any finite order-ideal lattice, not just the rectangle of schedules. The height conclusions use the extra assumption that one allowed exchange changes the final height by at most two and preserves parity, as in the [fixed-hot-order fold model](https://github.com/eliottcassidy2000/math/blob/2af577955e987d038fdc2df4a418b2905cff9d5f/research/hardy_gilbreath_post_merge_chronology_shelf_20261213.md).

## Projection to the interval between the centers

Write a schedule as the ideal of cells (i,j) with j≤y_i; the rectangular order is increased to the right in j and reversed in i. A legal exchange toggles one ideal cell. On any finite order-ideal lattice, distance is size of symmetric difference: remove ideals' differing maximal cells, then add the missing minimal cells, toggling only cells that must change.

Let A,B denote the centers as ideals. The metric interval is all ideals between A∩B and A∪B. Project any ideal J to its clipped ideal (J∪(A∩B))∩(A∪B). Remove extra cells over the union in maximal-first order and add missing cells of the intersection in minimal-first order. Such moves are legal because the union and intersection are ideals; each step reduces distance to both centers by one. Thus every feasible ideal can be brought into the center interval without leaving the two balls. If there are hard timing windows, their valid ideals themselves form an interval [W_−,W_+]; the same clipping first projects each center to that interval. For schedules in the windows, the distance to the original center is the distance to its clipped center plus the fixed clipping cost. Subtract that constant from each budget and apply the theorem inside the window interval.

## The interval becomes a rank slab after reorientation

Write U=A\B and V=B\A. No element of U is comparable with any element of V: either comparison would force its smaller element into the other ideal. Reorient the coordinates to move **from** A **to** B: remove an upset from U and add an ideal from V. These are freely combinable, because the common intersection is held and the two differing sets are incomparable. The interval is therefore itself the ideal lattice of the disjoint union of reversed U and ordinary V, with rank k equal to distance from A. The distance from B is then D−k. The two budgets keep exactly the ranks
```
max(0,D−q) ≤ k ≤ min(D,r).
```

Any rank k is connected by add–remove pairs through rank k+1: given two ideals of size k, add a minimal element of the target not yet present, then remove a maximal element outside that target. All predecessors of the added element were already present, and the removed element cannot precede the new one, since the target omits it. The intersection with the target increases by one per pair. If the slab contains at least two ranks, move each higher point down to the lowest rank by deletions and use its next rank for exchange paths. Thus it is connected by single steps. When r+q>D the only singleton slabs occur at an endpoint rank (or D=0), which is one ideal anyway.

At r+q=D the whole intersection lies in the center interval, and it consists exactly of the rank r. The same add–remove paths connect its points in the two-step graph. The intermediate is not generally feasible; hence terminal height differences along these paths are at most four, not two.

## Sharpness and transfer

The published example with hot drivers (3,4), two units, starting height 1, centers (0,1) and (1,2), and radii (1,1), is tight: D=2 and terminal values are {0,4}. Increasing either radius by one restores connectivity and fills height 2. Thus the extra total swap cannot be removed from a universal single-step guarantee. The same unweighted argument applies to any hypothetical schedule graph that actually has an order-ideal model and the local swap bound; it does not assert connectivity for arbitrary intersections of linear-extension inversion balls or separately weighted costs.

The [two-rail parity witness](https://github.com/eliottcassidy2000/math/commit/2c13ea) also uses path coordinates to isolate what a marked side sees, but does not supply the rank slab. The [weighted one-sign Rule 30 cover thresholds](https://github.com/eliottcassidy2000/math/commit/ae024e34167a16217bd3c44de70efa2dec132428) use a complementary orientation to make cuts nested; here reversing one side turns distances into complementary ranks. The [exact chronology repair radius](https://github.com/eliottcassidy2000/abstract-structures/commit/d683c8667d942d71f6b91e45fcb3b5cb5fbd2680) is compatible with this geometry but asks a different question about a single center. None of these operations is a legal reordering of actual consecutive prime gaps.

## Replay

The following exhaustively checks 258,105 nonempty intersections of small schedule balls, including 9,131 tight cases. The simple test driver family finds 44 tight intersections with a missing parity rung; no tested tight case has a larger gap.
```js
function all(h,r,j=0,a=[]){
 if(!h)return [a];
 let z=[];for(let v=j;v<=r;v++)z.push(...all(h-1,r,v,a.concat(v)));
 return z;
}
const d=(s,t)=>s.reduce((z,x,i)=>z+Math.abs(x-t[i]),0);
function connected(S,D){
 if(S.length<2)return true;
 const q=[0],seen=new Set(q);
 for(const j of q)for(let k=0;k<S.length;k++)if(!seen.has(k)&&d(S[j],S[k])<=D){q.push(k);seen.add(k);}
 return q.length===S.length;
}
function F(y,a,R,x){let j=0;for(let i=0;i<a.length;i++){while(j<y[i]){x=Math.abs(x-1);j++;}x=Math.abs(x-a[i]);}
 while(j<R){x=Math.abs(x-1);j++;}return x;}
let total=0,tight=0,loose=0,holes=0;
for(let h=1;h<=3;h++)for(let R=1;R<=4;R++){
 const U=all(h,R);
 for(const s of U)for(const t of U)for(let r=0;r<=h*R;r++)for(let q=0;q<=h*R;q++){
  const D=d(s,t),S=U.filter(y=>d(y,s)<=r&&d(y,t)<=q);
  if((S.length===0)!==(r+q<D))throw Error("empty");
  if(!S.length)continue;
  if(r+q>D){
   loose++;
   if(!connected(S,1))throw Error([h,R,s,t,r,q]);
  }else{
   tight++;if(!connected(S,2))throw Error("tight");
   const count=[...new Set(S.map(y=>F(y,[3,4,2].slice(0,h),R,1)))].sort((a,b)=>a-b);
   if(count.some((z,i)=>i>0&&z-count[i-1]>4))throw Error("large hole");
   holes+=+count.some((z,i)=>i>0&&z-count[i-1]===4);
  }
  total++;
 }
}

console.log({total,tight,loose,holes});
```
