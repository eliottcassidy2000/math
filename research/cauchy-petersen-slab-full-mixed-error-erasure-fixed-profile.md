# All fixed Petersen slab edge budgets, including mixed errors and erasures

This is the six-name problem with a known coordinate atlas, not the problem of reconstructing the full triangle register. [Littlewood](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) gives the one-lie model; [Gauss](https://github.com/eliottcassidy2000/math/blob/d60a0dd62583df44cf84faad795baeb84510c2b3/research/gauss-petersen-slab-two-lies-and-full-fixed-profile.md) independently gives the odd-distance table and a two-lie adaptive tree. Here the even-distance rows are included as well, so every mix of wrong and erased physical edges is covered. The [joint edge/triangle profile](https://github.com/eliottcassidy2000/math/blob/3f915ebf44c0aaa0ce05ce363731233c808ed552/research/riemann-petersen-slab-joint-edge-triangle-error-budget.md) is a different task.

For e erroneous and s announced erased reports, put D=2e+s+1. Minimum preselected physical-edge counts, for the listed D in ascending order:

    hidden name only, even D=2,4,…,24:
    5, 8, 12, 15, 20, 23, 27, 30, 35, 38, 42, 45
    hidden name + global sign, even D=2,4,…,20:
    6, 10, 14, 18, 24, 28, 30, 36, 40, 44

    hidden name only, odd D=1,3,…,23:
    4, 7, 11, 14, 19, 22, 26, 29, 34, 37, 41, 44
    hidden name + global sign, odd D=1,3,…,21:
    5, 9, 13, 15, 21, 25, 29, 33, 38, 43, 45

For example: one wrong and one erased report needs 8 unsigned or 10 signed reads; two wrong and one erased need 12 or 14. With full 45-edge readout the distances are 24 unsigned and 21 signed. Larger demands are impossible even adaptively in the no-reread model: a common full corrupted tape, with matching erasure positions, can answer either candidate's queries.

## Exact capacity argument and reproducible check

Each physical edge tests membership in one two-name set. Each logical pair has three different physical copies, not permission to reread an edge. The bank is therefore a multigraph with weights 0…3 on K₆. For each pair of distinct names the Hamming distance is the sum of multiplicities of query pairs meeting it in exactly one element. For a bank of size m, require every distance d to be ≥D; in the signed case also require d≤m−D because crossing signs complements one word. The pair of opposite signs at the same name is already distance m. These bounds are necessary and sufficient by erasing up to s differing positions and then splitting any residual disagreements between two error balls.

Each query contributes to eight of the fifteen distinct-name distances. The signed upper bounds thus also impose 8m≤15(m−D). Start the search at ceil(15D/8) unsigned or ceil(15D/7) signed. At a partial bank with r edges left and c remaining compatible pair types for one distance, that distance can increase by at most min(r,3c) and by at least max(0,r−3(15−k−c)), where k is the number of types already processed. The bounds only prune infeasible banks; all other weights are searched.

```js
const E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push((1<<i)|(1<<j));
const hit=E.map(a=>E.flatMap((b,j)=>a&b && (a&b)!==a ? [j]:[]));
const R=Array.from({length:16},(_,k)=>E.map((_,j)=>
    hit.slice(k).filter(a=>a.includes(j)).length));
function solve(m,D,signed) {
  const w=Array(15).fill(0), d=Array(15).fill(0);
  function go(k,r) {
    for(let j=0;j<15;j++){
      const c=R[k][j];
      if(d[j]+Math.min(r,3*c)<D ||
         (signed&&d[j]+Math.max(0,r-3*(15-k-c))>m-D))return false;
    }
    if(k===15)return r===0;
    for(const x of [1,0,2,3])if(x<=r&&r-x<=3*(14-k)){
      w[k]=x;
      for(const j of hit[k])d[j]+=x;
      if(go(k+1,r-x))return true;
      for(const j of hit[k])d[j]-=x;
    }
    return false;
  }
  return go(0,m)?w:null;
}
for(const signed of [false,true])for(let D=1;D<=(signed?21:24);D++){
  let m=Math.ceil(15*D/(signed?7:8)), w;
  while(!(w=solve(m,D,signed)))m++;
  console.log(signed,D,m,w.join(""));
}
```

A complete K₆ layer of 15 queries adds eight to every unsigned distance and seven to every cross-sign distance. In the physical range the unsigned optimum repeats by +15 reads per +8 required distance throughout. For signed distance, adding seven behaves differently near the first layer (D=1→8 needs 13 extra; D=3→10 needs 15; D=4→11 needs 15; D=7→14→21 is exactly additive). The replay includes every weight, not just banks constructed by adding/dropping uniform layers.

## Transfers checked

- [Gilbreath physical gate bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md): the full corrupted tape is also an adaptive converse here, but the legal observations are pair-incidence rows, not the Boolean containment rows of a Pascal stencil.
- [Cube/Pollock signed addresses](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md): forgetting the sign or forgetting the name are distinct projections. The additional signed upper bound measures precisely what is lost by folding the two orientations together.
- [Higher folded slabs](https://github.com/eliottcassidy2000/math/blob/de31df06ae58227a48ac70156fa6807b9976adef/research/lagrange-hypersimplex-triangle-bias-reconstructs-folded-distance.md): triangle symmetry can disappear while an instrument's unknown reversal still needs calibration. The tables here do not extend automatically to selectable four-name questions in the ten-name slab.
