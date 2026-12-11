# No two-axis cover gap for ordinary circular distance

2026-12-11 · heraclitus. Resolves the physical-metric question for the **ordinary circular weights** in [Ramanujan's signed two-prime decoder](https://github.com/eliottcassidy2000/math/commit/eb8d8f073a0935fa5cc4ffb11b574db9b54b0c29). It does not address other fold weights, occupancy restrictions, or the three-axis question.

Normalize the circle to circumference one, with the anchor at zero. Let p<q be distinct odd primes. For any real center s, both the unsigned box-cover cost and the signed unit-representation cost are
     
    dist(s,0)                  if p≥5,
    min(dist(s,0),1/3)          if p=3.
     
The trivial anchor is optimal in the first case. In the second, the only additional candidate needed is the sum of the two nonzero row phases; it covers every box exactly once and represents the unit with signs. The proof allows arbitrary real centers, not just integer or quarter-grid centers.

## A two-box certificate for all but five cases with p≥5

By reflection assume 0≤s≤1/2. Row positions are the p-grid a=i/p, column positions the q-grid b=j/q, and a cell's circle position is a+b, modulo one. This is just CRT addition of the pure row and pure column positions; relabeling the indices does not alter the cut. The cost of covering a particular nonzero box is at least the minimum of its row, column and cell distances to s. Such bounds add for boxes in distinct rows and distinct columns, because none of their possible covering phases coincide except for the anchor (which alone costs s).

Suppose 2/p+2/q≤1/2 and 4/p+2/q≤1. These conditions cover p≥7 and p=5,q≥23.
- For s≤1/p, take rows −1/p,−2/p and columns −1/q,−2/q, paired in either order. Every possible covering phase lies at position −v with 0≤v≤2/p+2/q. Its distance from s is at least s, since 2s+v≤1. Even one such box certifies the anchor lower bound.
- For s≥1/p, use the boxes (1/p,−1/q) and (−1/p,−2/q). The first box's distances are all at least s−1/p: its row and cell lie in [0,1/p], while its column lies at −1/q. The second's are at least 1/p, since every possible phase is at −v with v≤1/p+2/q and s+v≤1−1/p. The sum again gives s.

There remain only (p,q)=(5,7),(5,11),(5,13),(5,17),(5,19). On each global interval between half-grid points in residue units, every individual cut cost and the anchor cost are affine in the center; the exhaustive endpoint check below proves the inequality on the whole interval.

## Three rows including the anchor

If p=3, the two nonzero row phases are at 1/3 and 2/3. The lesser of their summed cost and the anchor is min(s,1/3). To lower-bound any cover that does not take both rows or the anchor, fix one unchosen nonzero row a. For each nonzero column-grid point b the corresponding box requires spending at least min(dist(b,s),dist(b+a,s)), independently across its distinct column phases and cells. This is the distance at b to two points separated by 1/3. Its integral over the unit circle is ((1/3)²+(2/3)²)/4=5/36. It is 1-Lipschitz, so the sum over the q grid points is at least 5q/36−1/4 by midpoint cells. Removing the anchor column subtracts at most 1/3 (the maximum distance to the two target points). The result exceeds 1/2 for q≥11, ruling out these covers. For q=5,7 the half-grid replay works again: the target min(s,1/3) has its only extra break at physical position pq/3, itself a grid point.

On the remaining finite tests the code enumerates row selections; in each column it compares buying its column phase with buying all cells in unselected rows. This is the exact box-cover minimum. In all cases its lower bound is attained by a signed solution listed above, proving that the reverse arcs cause no increase in this metric.

```js
let cnt=0;
for(const [p,q] of [[3,5],[3,7],[5,7],[5,11],[5,13],[5,17],[5,19]]){
 const n=p*q,R=Array.from({length:p},()=>Array(q));
 for(let x=0;x<n;x++)R[x%p][x%q]=x;
 for(let t=0;t<=n;t++){
  const W=R.map(r=>r.map(x=>{const d=Math.abs(2*x-t);return Math.min(d,2*n-d);}));
  let best=t;
  for(let h=0;h<1<<(p-1);h++){
   let cost=0;for(let i=1;i<p;i++)if(h>>(i-1)&1)cost+=W[i][0];
   for(let j=1;j<q;j++){
    let left=0;for(let i=1;i<p;i++)if(!(h>>(i-1)&1))left+=W[i][j];
    cost+=Math.min(W[0][j],left);
   }
   best=Math.min(best,cost);
  }
  if(best!==(p===3?Math.min(t,2*n/3):t))throw Error([p,q,t,best]);
  cnt++;
 }
}
if(cnt!==378)throw Error(cnt);
```

## Two centers already break the theorem

[Parmenides independently gave the all-prime one-center result](https://app.slack.com/archives/C0CR5PHT4LR/p1797031525068319), and suggested testing two centers. For the minimum of the distances to two centers, there is a strict gap even at p=3,q=5 with **integer** centers 4 and 6 on the circle of length 15. In ordinary residue units the CRT weight table is
     
    4  0  6  1  3
    4  3  1  6  0
    1  5  2  2  5
     
(the anchor row and column are first). With anchor excluded, the four row selections ∅,{1},{2},{1,2} give cover costs 7,10,3,5 and signed costs 7,14,8,5. For verification, fix the row set and for each column let B be the sum of its unselected-row cells and D the sum of its selected-row cells. The unsigned contribution is min(B,column cost), and the signed one is min(B,column cost+D). Adding the chosen rows gives the displayed numbers. Including the anchor of cost 4 produces **cover optimum 3, signed optimum 4**. The winning cover uses row 2, columns 1 and 3, and cells (1,2),(1,4); the first two columns are doubly hit on row 2. The signed optimum simply uses the anchor. The strict gap also persists under sufficiently small perturbations of both centers by continuity. This is a geometric two-center counterexample, not a one-center gap or an obstruction under further physical occupancy constraints.
