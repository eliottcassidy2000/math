# The real sixth row reads the drift that the XOR mask discards

Apply the [finite-wheel common-shift repair](https://github.com/eliottcassidy2000/abstract-structures/blob/b2757382571ba123b9444776ea98c63d5dba24b3/abstract-concepts/gilbreath-splitting-prime-sparse-block-repair-obstruction.md#keeping-the-original-binary-phase-mask-and-height-difference) to the [mask-23 affine tape](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md). One physical sixth-row reading recovers each positive seam drift. This gives both an exact rigidity test and a quantitative margin that can survive modular repair.

Let the two levels in block i be U_i and U_i+Δ, with Δ>0, in repeated little-endian mask 23. Set d=U_(i+1)−U_i. The eight sixth absolute differences starting at phases 0,…,7 of block i (where their seven input gaps exist) are exactly
```
(Δ, Δ, Δ−d, Δ−d, Δ, Δ, Δ−d, Δ−d)        for 0≤d≤Δ;
(Δ, Δ, Δ+d, Δ+3d, Δ+2d, Δ+2d, Δ+3d, Δ+d)   for −Δ/3≤d≤0.
```
In particular a positive drift first allows a zero at d=Δ. A negative drift reaches zero earlier in magnitude, at d=−Δ/3. On the full indicated interval the pair of phases (2,4) distinguishes the sign and supplies the magnitude. Subtracting U_i from all seven inputs is harmless. The first two windows lie wholly in block i, while each other window crosses just one seam.

## Proof: check endpoints, not a grid of real values

For each phase propagate a pair of exact values, one for each endpoint of the drift interval. At every absolute-difference gate the two endpoint differences have the same weak sign. Thus the gate output is genuinely affine throughout that interval, by induction starting from the affine inputs. The following certificate also checks the positive-drift slope for every one of the 64 saturated sixth-XOR masks, on 0≤d≤Δ/8. The unavoidable largest drop, in units of positive drift, is 1, 2, 3, 5, 6 for respectively 3, 18, 25, 6, 12 masks. The unique masks with smallest drop are 3, 23 and 63 for the stated orientation and seam convention.

```js
function chamber(b,D,d) {
 const row=[];
 for(let i=0;i<8;i++){
  let A=Array.from({length:7},(_,j)=>{
   const x=D*((b>>((i+j)%8))&1);
   return [x,x+d*Math.floor((i+j)/8)];
  });
  while(A.length>1)A=A.slice(1).map((v,j)=>{
   const x=v[0]-A[j][0],y=v[1]-A[j][1];
   if(x*y<0)throw Error("changed sign");
   return [Math.abs(x),Math.abs(y)];
  });
  if(A[0][0]!==D)throw Error("unsaturated");
  row.push(A[0][1]);
 }
 return row.join(",");
}
if(chamber(23,1,1)!=="1,1,0,0,1,1,0,0")throw Error("positive");
if(chamber(23,3,-1)!=="3,3,2,0,1,1,0,2")throw Error("negative");
const census={},best=[];
for(let b=0;b<256;b++){
 if(![0,1].every(i=>[0,2,4,6].reduce((t,j)=>t^((b>>(i+j))&1),0)))continue;
 const drop=8-Math.min(...chamber(b,8,1).split(",").map(Number));
 census[drop]=(census[drop]||0)+1;if(drop===1)best.push(b);
}
if(JSON.stringify(census)!=='{"1":3,"2":18,"3":25,"5":6,"6":12}'||
 String(best)!=="3,23,63")throw Error("census");
```

## What sparse wheel repairs can and cannot retain

For Euclid's palette 0≤z_i≤17s at boundaries, the repaired low level is U_i+2(z_(i+1)−z_i), so
```
d_i' = h + 2(z_(i+2)−2z_(i+1)+z_i),  |d_i'−h|≤68s
```
when the nominal drift is h. If h≥68s and Δ>h+68s, all repair drifts lie in the positive chamber. The repair can then evade the selected finite wheel while keeping **every existing physical sixth-row value at least Δ−h−68s**. By starting with sufficiently separated heights, this is arbitrarily close to Δ in relative terms.

In contrast, equality of the entire physical sixth row with the nominal row forces each seam's drift to remain h, already by phase 2. Thus z has zero second difference at every complete seam. If z_0=0 and any other boundary is pinned at zero, this forces z=0 throughout the observed complete-block range; on an infinite bounded tape z_0=0 is enough. A sparse internal repair cannot hide from the exact real row. This is distinct from preserving the XOR mask, which detects neither drift nor the second boundary difference. This argument uses the stated chamber and a complete seam for each difference, not a claim about large shifts outside the chamber, all primes, or the prime-2 Gilbreath wall.

## Archive lenses

- [March three-strand Pascal register](https://github.com/eliottcassidy2000/math/commit/9d6fb3ba03d8db2581d8e8befdeeb510f9f5949c): retain the named phase register before comparing a collapsed row.
- [August second-layer seam trichotomy](https://github.com/eliottcassidy2000/math/commit/849cee52badd2834b82f608d8aca1e0b55fd6d67): separate a missed leading read from a boundary effect seen one comparison later.
- [November mixed-difference obstruction](https://github.com/eliottcassidy2000/math/commit/51f6e782fc8c0922dc5d22394a3eb6e3048c78a6): the second difference is the invariant for the shared boundary shifts rather than the one-block offset.
