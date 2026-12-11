# Exact two-bit address probes for radix-seven clone fibers

The degree-16 quartet was found independently in [our physical replay](https://github.com/eliottcassidy2000/math/blob/765bc9be99539a476d750e7664d5141b50c67757/05-knowledge/results/hadamard_ferrers_radix_seven_homometric_clone_fibers_20261211.md) and Kaczynski's packet. Its product already freezes both clone jumps and their interaction. Its surviving address has an optimal, completely nonadaptive readout: **exactly 2k one-bit probes on a k-layer physical middle word**, with the probe locations fixed in advance.

Write A={0,1,3,6,11,12,16}, B={0,1,5,10,11,13,16}, and A*,B* for their reflections. Membership of exponents 1 and 3 distinguishes A,B,A*,B* by 11,10,00,01 respectively.

In the product Z(X)=∏ P_j(X^(7^j)), read coefficients at exponents 7^j and 3·7^j for j=0,...,k−1. In either coefficient, reduction mod 7 forces the 0 term in the first factor (0 is its unique representative of residue 0); divide by 7 and repeat until level j. No higher factor can contribute because the remaining exponent is less than 7. Therefore these two raw coefficients equal the two membership bits of P_j. This is nonadaptive even though general residue decoding proceeds recursively. There is no division by an already decoded polynomial and no subtraction of an earlier measurement.

Physically, after the two marked rail positions and the middle positions have been named, query the directed comparison of the apex with the middle vertex at each specified offset (the apex beats L, and L encodes 1). The other 3l+3−2k vertex positions need not be observed. A binary decision tree of depth less than 2k cannot separate 4^k starts, even if its queries are adaptive and not restricted to these comparisons. The fixed probes reach this bound. After decoding the layer choices, the exact autocorrelation height identity recovers the original start and thus all four clone counts from the shared response triple.

For scale, the quartet’s span 16 is the smallest possible for four normalized seven-point motifs that are complete residues mod 7 and share one difference list. The following finite enumeration uses the forced endpoints 0 and d, chooses five interior positions with the five remaining residues, and groups by the positive-difference multiset. It considers 144 complete-residue sets at spans 6 through 16. The maximum group size before span 16 is two, and at 16 there is exactly one four-way group. This minimality is scoped to the seven-point complete-residue model.

```js
const assert=require("node:assert/strict");
const key=a=>a.flatMap((x,i)=>a.slice(0,i).map(y=>x-y)).sort((a,b)=>a-b).join(",");
const census=[];
for(let d=6;d<=16;d++){
 const groups=new Map();let total=0;
 function go(v,mask,lo){
  if(v.length===6){const a=[...v,d],s=key(a);if(!groups.has(s))groups.set(s,[]);groups.get(s).push(a);total++;return;}
  for(let x=lo;x<d;x++){
   let b=1<<(x%7);if(mask&b)continue;go([...v,x],mask|b,x+1);
  }
 }
 if(d%7)go([0],1|(1<<(d%7)),1);
 const sizes=[...groups.values()].map(x=>x.length);
 const max=Math.max(0,...sizes),quads=[...groups.values()].filter(x=>x.length===4);
 census.push([d,total,groups.size,max,quads.length]);if(d===16)assert.equal(quads.length,1);else assert.equal(quads.length,0);
}
console.log(census);
```
