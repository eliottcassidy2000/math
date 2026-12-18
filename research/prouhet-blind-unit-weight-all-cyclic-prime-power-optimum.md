# The exact blind list size over every cyclic prime-power wheel

Fix m groups and require uniform unit-weight sums modulo p^h on every survivor set of size at least s. Set r=m−s+1 and d=ceil(r/(p−1)), and allow at most s−1 groups to be immobile. The optimum is

    p^(h+d−1)

for **all** p,h,r. Every feasible equally weighted list has size divisible by this number by [the cyclic augmentation-ideal lower bound](https://github.com/eliottcassidy2000/math/blob/73198d3228e724bae91ee3ad9aae8532d9c2a5fa/research/prouhet-blind-unit-weight-cyclic-prime-power-board-bound.md). The earlier upper bound stopped being sharp at r≥p²; the following removes that cutoff.

## An overlapping digit-window bank

Use the binary sliding windows from [Hardy's independent mod-four construction](https://github.com/eliottcassidy2000/math/blob/7fa94c1a43971f1a377191599501dcef8b837f44/research/hardy-prouhet-cyclic-four-blind-sampler-gaussian-obstruction.md), with a base-p modification. Pin s−1 groups, including any immobile ones. Partition the r active groups into d ordered bins of capacity p−1. Publish all strings of d+h−1 independent base-p digits B_(1−h),...,B_(d−1). Each group in bin j (indexed 0 through d−1) uses the same h-digit window
```
X_j = B_j + p B_(j−1) + ... + p^(h−1) B_(j−h+1) mod p^h.
```

A survivor set gives counts c_j in 0,...,p−1, not all zero. Let j0 be the first nonempty bin. For a=0,...,h−1 the coefficient of B_(j0−a) in the survivor sum is p^a times a p-unit congruent to c_(j0) mod p. Earlier bins are empty; any contribution to that digit from a later bin is a multiple of p^(a+1). Condition on all other digits. The h displayed digits map bijectively onto Z/p^h: use the output modulo p to select a=0, then use each next output digit after subtracting the already determined contribution. This accounts for ordinary carries and does not assume that the residue group is a field.

Thus one copy of each p-ary string gives exactly p^(h+d−1) boards. The binning is essential: it turns nonzero counts into p-units, without asking for robustness to arbitrary weights. For example, **four effective groups mod 4 need 32 boards** and **nine effective groups mod 9 need 729 boards**. Neither list is asserted to remain uniform on the prime subset.

## Exact replay

```js
function verify(p,h,r) {
 const q=p**h,d=Math.ceil(r/(p-1)), N=p**(d+h-1);
 const sizes=Array.from({length:d},(_,j)=>Math.min(p-1,r-j*(p-1)));
 let tests=0;
 function go(C){
  if(C.length<d){for(let c=0;c<=sizes[C.length];c++)go([...C,c]);return;}
  if(C.every(c=>!c))return;
  const hist=Array(q).fill(0);
  for(let x=0;x<N;x++){
   let y=0;
   for(let j=0;j<d;j++)y+=C[j]*(Math.floor(x/p**j)%q);
   hist[y%q]++;
  }
  if(hist.some(v=>v!==N/q))throw Error([p,h,r,C]);
  tests++;
 }
 go([]);return [N,tests];
}
const cases=[[2,2,4],[2,3,6],[3,2,9],[3,3,12],[5,2,13]];
if(String(cases.map(x=>verify(...x)))!=="32,15,256,63,729,161,6561,728,3125,249")throw Error("check");

```
