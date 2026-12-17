# Two consecutive window lengths saturate an orbit CRT lattice

Start from [reflected CRT at aligned thresholds](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/research/lonely-runner-reflected-crt-all-aligned-thresholds.md) and [the original winding certificate](https://github.com/eliottcassidy2000/math/blob/1c49acc65698fad01d129d78b1eeea2a65bc5ff7/research/littlewood-crt-interval-winding-and-cyclic-parity-readout.md). An unaligned threshold can change the type of Smith certificate, rather than just the winding. In a whole explicit band it forces **no torsion** at all, even for orbit folds more general than reflection.

## Consecutive-length orbit saturation

Partition a cyclic q-lane into any nonempty named blocks, and assign to each cyclic interval its column on blocks: a block gets 1 if the interval avoids it entirely, 0 otherwise. Suppose the bank has every translate of length k and every translate of length k+1, with 0≤k<q. Then the image is the full coordinate lattice on exactly those blocks that admit a length-k interval disjoint from them. The other coordinates are zero.

Indeed, if a block avoids such an interval then one of its cyclic gaps has at least k consecutive outside vertices. Take the last k positions in this gap, and lengthen that interval by the very next vertex. The new vertex belongs to the named block, and belongs to no other block. Subtracting the two columns gives that block's unit vector. Conversely, a block that cannot avoid a k-interval also cannot avoid a k+1 interval. This uses the actual endpoint mark: a rank from either one length alone cannot give the two-column signed receipt. The same proof applies if further columns are included but have no support on the dead coordinates.

## Physical CRT threshold band

Let q,r be coprime with r>q, and include every unit speed in a subgroup acting on the q-coordinate and fixing the r-coordinate (each speed is 1 modulo r). Take the **inclusive** separation threshold K/(qr), with 0<K<qr/2 and K=mr+s, 0<s<r. Use row coordinate z=r⁻¹(t mod q), column coordinate y=t mod r, chosen in [0,r). For one speed the excluded arc in j for t=y+rj consists of the integers in the open interval ((−K−y)/r,(K−y)/r) modulo q. Its length is
```
2m + [y<s] + [y>r−s].
```
Indeed the lower endpoint index is −m−[y>r−s] and the upper is m−1+[y<s]. The arc is translated by r⁻¹y in z, and the starting correction is constant on each region where the two predicates are fixed. Taking the common-good chart over the subgroup means that a row orbit is good precisely when the excluded arc misses that entire orbit.

If q≤s≤r/2 and r−2s+1≥q, the columns y=0,…,s−1 and y=s,…,r−s contain every starting class for the two lengths k+1 and k respectively, where k=2m. All other columns use only these lengths. If s>r/2, the same conclusion holds with k=2m+1 provided r−s+1≥q and 2s−r−1≥q, by taking y=0,…,r−s and y=r−s+1,…,s−1. Thus in either band the Smith form consists entirely of unit factors and zeros. In the original q rows the block-indicator lattice is primitive: choose one representative per block to split it off. The rank, over any field, is the number of orbits whose greatest cyclic gap between successive members is strictly greater than k.

For the reflection subgroup this means the orbit of i, for 0≤i≤floor(q/2), is active precisely when max(2i,q−2i)>k. For instance q=14, r=47 and K=61 give eight nonzero Smith factors, all 1. At the preceding aligned K=47 the [reflected formula](https://github.com/eliottcassidy2000/math/blob/10d88cbf0016e20d4b1585ce1a75edb8c0bba589/research/lonely-runner-reflected-crt-all-aligned-thresholds.md) has the same rational rank eight, but an order-three torsion defect. Thus a strictly smaller common-good set can generate a strictly larger integral lattice.

## Boundary

This is an explicit basis with two named columns per active orbit. It does not infer a good time from rational rank, and does not apply to non-subgroup compositions or narrow column bands lacking complete starts. For the latter a next test is the exact condition for the mod-three torsion in the reflected aligned family to disappear as s first becomes positive. Compare the [named arithmetic clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/self-reference-versus-named-arithmetic-clock.md) and the [signed seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md): just one changed block boundary can carry the entire repair.

## Exact replay

The following checks 1427 reflected CRT charts in the lower band, including both the active orbit condition and the actual two-column receipt.

```js
(()=>{const mod=(a,m)=>(a%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):a;
let n=0;
for(let q=3;q<=23;q++)for(let r=3*q;r<=3*q+5;r++)if(gcd(q,r)===1)
for(let s=q;s<=r/2&&r-2*s+1>=q;s++)for(let m=0;2*(m*r+s)<q*r;m++){
 const k=2*m,K=m*r+s,Q=q*r;let v=1;while(v%q!==q-1)v+=r;
 let C=new Set(),active=0,h=(q>>1)+1;
 for(let y=0;y<r;y++){
  let bits=0;
  for(let i=0;i<h;i++){
   let t=y;while(t%q!==r*i%q)t+=r;
   let z=v*t%Q, g=Math.min(t,Q-t,z,Q-z);
   if(g>=K)bits|=1<<i;
  }
  C.add(bits);active|=bits;
 }
 for(let i=0;i<h;i++){
  if(Boolean(active>>i&1)!==(Math.max(2*i,q-2*i)>k))throw Error(["active",q,r,m,s,i]);
  if(active>>i&1&&!Array.from(C).some(a=>C.has(a^(1<<i))))throw Error(["certificate",q,r,m,s,i]);
 }
 n++;
}
if(n!==1427)throw Error(n);})();
```
