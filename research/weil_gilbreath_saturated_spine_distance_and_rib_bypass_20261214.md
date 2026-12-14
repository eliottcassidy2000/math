# Gilbreath: a saturated shortest-path test for hot-rib bypass

This extends the [named high-spine budget](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md) with a test that does not need to name the larger parent first. It applies to any cone of adjacent absolute differences, including cones on consecutive-prime half-gaps. It does **not** establish that a path from the actual prime-3 wall encounters a rib.

Let the nonnegative integer inputs be bounded by U, let h(v) denote cell height, and let a backward edge from v choose one input p and leave sibling s. Give this edge cost h(s). A top seed x costs U−h(x). Then:

1. The least cost of a backward path from v to the top is exactly U−h(v).
2. On any prescribed allowed family of paths, its minimum is the exact deficit plus an even, nonnegative penalty (or infinity if no path remains). Penalty zero holds precisely when some allowed path always takes a larger parent, with either choice allowed at a tie.
3. For a threshold H, the exact near-cap deficit and feasibility of a greedy bypass can be read using just the sibling colors 0,1,…,H,overflow and the seed colors min(H+1,U−h(x)). No comparison bit or exact middle height is needed. Compute the unrestricted and allowed distances, saturated at H+1. The cell is near cap iff the unrestricted distance is ≤H; for such a cell a greedy bypass exists iff the two distances agree.

## Proof and local palette lower bound

For one edge, with a=h(p) and b=h(s), its excess over the deficit increment is

    b − ((U−h(v)) − (U−h(p)))
      = b−a+|a−b| = 2 max(b−a,0).

Summing telescopes, including the seed cost. A path taking the larger parent at every step exists, so the unrestricted minimum is exact. Equality on an allowed path requires that each nonnegative excess vanish. To compute local distances, take the smaller of the two candidate costs (discard a forbidden edge or seed), starting with the seed costs. Nonnegative costs allow all additions and minima to be saturated at H+1 with no loss at threshold H. Path restrictions such as avoiding a named vertex/edge set just delete those vertices or edges. For an arbitrary named family the formula still holds; an efficient recurrence may require a state to recognize the family.

The sibling colors are optimal among common, location-independent encodings of the **sibling read** evaluated with the selected parent's deficit available independently. For U≥2H+1 and 0≤x<y≤U with x≤H, take a one-edge query with parent height a=U−H+x. Sibling x gives edge plus parent deficit exactly H; sibling y gives >H. This distinguishes all H+2 colors for the edge budget, even without requiring that it be the ultimately selected minimum. For x,y≤H+1 used as canonical representatives, the same test distinguishes the full one-cell apex as long as y≤a. In the sole remaining canonical case H=0, U=1 the representatives x=0,y=1 still satisfy y≤a. Thus replacing all orange heights by one bit works only if the budget does not distinguish them.

## The two hot ribs at their first meeting

When a cell has both parents above H, both outgoing backward edges already cost at least H+1, and the cell has height at most U−H−1. In the [growing hot-rib prime result](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md), this applies at the first shared child whenever both marked parents are still above the chosen budget H. A near-cap greedy path cannot traverse that child. It also cannot take an interior parent and leave a hot rib as the sibling. This makes the two-rib obstruction an explicit deletion test: the forbidden edges cost overflow, and a named bypass can be audited by whether deleting its complement changes the minimum. It does not rule out routes missing the entire configuration, nor prove that the actual prime left wall is binary.

Three reusable archive roles: the [reverse component read](https://github.com/eliottcassidy2000/math/blob/1b70d540953bf1093d83df9dc5941e3c9c5b13b1/research/hadamard_gilbreath_exact_reverse_reset_capacity_20261214.md) keeps a named entrance rather than the total charge; here the allowed route is likewise separate from the unrestricted optimum. The [four-zero carry chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) separates sign from parity; here the discarded comparison leaves an even excess, not equality. The [last-dominant-driver atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-last-dominant-driver-top-safe-band.md) separates the top band from the next hole. Here saturation similarly retains exactly the cap band, while distinguishing a lost attaining route from an unchanged band.

## Exact first exit and an actual-prime test

On a one-sided rib, write r_0 for its seed, r_j for its height after j folds, and c_j for the interior parent in that fold. Let d_j be the unrestricted deficit of that interior parent. From rib cell t, a path either never leaves the rib (cost U−r_0+Σ_{i=1}^t c_i), or first leaves at fold j≤t (minimum cost d_j+r_{j−1}+Σ_{i=j+1}^t c_i). The minimum of these alternatives is U−r_t. To restrict exits, take only the permitted j and disallow the no-exit term if wanted. Subtracting the unrestricted minimum gives the exact even price of the restriction. All these prices up to the budget are readable with the same saturated palette.

For the checked actual-prime example in [the concurrent prime-run excision proof](https://github.com/eliottcassidy2000/math/blob/65b44eb8db9eb925ac12493a3b52c62600eb57fe/research/gilbreath_prime_run_near_cap_excision_20261214.md), the half-gaps are (3,15,15,20), with cap 20. At the first left rib cell the deficit is 8: following the rib to its own seed costs 32, leaving the rib costs 8. At the first right rib cell the deficit is 15: following the rib costs 15, leaving costs 25. At their shared apex, the costs of the left-only and right-only entrances are 13 and 27. Restricted entrances thus cost 0 and 14 extra, respectively. The excision theorem gives a stronger prime-specific conclusion below the modular floor, excluding both positive-depth ribs entirely. At higher budgets the first-exit formula says which entrances survive and their exact excess.

## Finite replay

All 97,655 words over 0,…,4 through width 7: 9,552,000 saturated deficit checks and 659,180 endpoint-restricted checks. These are supplemental finite tests; the path theorem follows by telescoping.

```js
function replay(){
let tapes=0, checks=0, avoid=0;
for(let w=1;w<=7;w++)for(let k=0;k<5**w;k++){
 const U=4,top=Array.from({length:w},(_,i)=>Math.floor(k/5**i)%5),tri=[top];
 while(tri.at(-1).length>1){const a=tri.at(-1);tri.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])))}
 for(let H=0;H<=U;H++){
  const K=H+1,C=x=>Math.min(K,x);
  let d=top.map(x=>C(U-x));
  for(let t=1;t<w;t++){const row=tri[t-1];d=d.slice(1).map((v,i)=>C(Math.min(d[i]+C(row[i+1]),v+C(row[i]))));
   if(d.some((v,i)=>v!==C(U-tri[t][i])))throw Error("saturated distance");
   checks+=d.length;
  }
 }
 for(let leaf=0;leaf<w;leaf++){let d=top.map((v,i)=>i===leaf?U-v:Infinity);
  for(let t=1;t<w;t++){const row=tri[t-1];d=d.slice(1).map((v,i)=>Math.min(d[i]+row[i+1],v+row[i]));}
  const delta=d[0]-(U-tri.at(-1)[0]);if(delta<0||delta%2)throw Error("path penalty");avoid++;
 }
 tapes++;
}
return {tapes,checks,avoid};
}
console.log(replay());
```
