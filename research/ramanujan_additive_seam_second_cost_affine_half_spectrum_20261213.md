# The affine-half spectrum of every second-cost seam mask

Let q=2^r≥32,768. By the [all-ranks gap](https://github.com/eliottcassidy2000/math/commit/6966bb0372208cef3291c9da204542fc7a703689) and the [second-cost classification](https://github.com/eliottcassidy2000/math/commit/f7dc376776b220795485682da840dddc973c0868), each second-cost mask comes from one edit at a named vertex v of a minimum mask, by adding a covector d with nonzero restriction to the common fiber direction K. The following profile is universal, independent of the mask and edit: among the 2(q−1) affine halves, the deviations above the half-size minimum M₀(q/2) are exactly

| Deviation | Number of affine halves |
|---:|---:|
| 0 | q−7 |
| 3q/16 | q−16 |
| q/4 | 7 |
| q²/64 | 7 |
| q²/64+q/8 | 7 |

In particular **q−7 halves are exact minimizers**, and **q−16 are themselves single-row edits of an optimal half**, attaining the half-size second cost when q/2 is in the exact-gap range. The table counts every affine half with its named normal, not only a set of parallel pairs.

## Proof

Write a for a nonzero binary normal. If a does not annihilate K, each of the two opposite halves meets each full fiber in q/16 sites. Its unedited cost is exactly M₀(q/2). The half avoiding v is never affected, giving q−8 optimal halves, one for each such normal. For the half containing v there are three cases.

1. If a=d, the added covector vanishes on differences within the half. This half is optimal as well.
2. If a and d agree upon restriction to K but a≠d, the change is nonzero on the half direction, so toggles q/4 edges. It vanishes on K∩ker a, so no formerly bad edge is toggled. Exactly seven normals have this property, giving deviation q/4.
3. If the two restrictions differ, d is nonzero on K∩ker a. The q/4 toggles now include q/32 previously bad edges, yielding net 3q/16. There are q−16 such normals.

For each of the remaining seven normals a in K⊥, each half contains four whole fibers of size q/8. Its unedited cost is 4·binom(q/8,2)=M₀(q/2)+q²/64. If the half contains v the edit toggles q/4 edges, with q/16 formerly bad, giving an additional q/8. The opposite half retains its original cost. The total number of halves counted is 2q−2, as required. The same local calculation applies to any single-row edit where the eight equal affine fibers exist, whether or not the unrestricted gap is known at that size.

## Replay

The replay directly scans every normal and both halves for sample constructed masks, using arithmetic in the quotient chart rather than a search over covectors.

```js

const par=n=>{let z=0;for(;n;n&=n-1)z^=1;return z;};
for(const q of [64,128,256]){
 const v=7,d=13,s=q/16,base=8*s*(s-1)/2, out=new Map();
 for(let a=1;a<q;a++)for(let b=0;b<2;b++){
  const bins=Array(8).fill(0);
  for(let x=0;x<q;x++)if(par(a&x)===b)bins[x&7]++;
  let M=bins.reduce((z,c)=>z+c*(c-1)/2,0);
  if(par(a&v)===b)for(let x=0;x<q;x++)if(x!==v&&par(a&x)===b&&par(d&(x^v)))M+=(x&7)===(v&7)?-1:1;
  const k=M-base;out.set(k,(out.get(k)||0)+1);
 }
 const ex=[[0,q-7],[3*q/16,q-16],[q/4,7],[q*q/64,7],[q*q/64+q/8,7]];
 if(JSON.stringify([...out].sort((a,b)=>a[0]-b[0]))!==JSON.stringify(ex))throw Error(JSON.stringify([...out]));
 console.log(q,ex);
}

```

## Third-cost spectrum

By [the third-cost classification](https://github.com/eliottcassidy2000/math/commit/1af52303d49a6197677ae9818b19c2d9c040ef3e), from q≥65,536 the third-cost mask is a one-row edit with nonzero d in K⊥. Its half deviations are **0, q/4, q²/64, q²/64+q/4**, with respective multiplicities **q−8, q−8, 8, 6**. Indeed for each normal outside K⊥ the avoiding half is optimal and the containing half gains q/4 new bad edges with none removed. For a normal in K⊥ both halves have the baseline excess q²/64. One of these normals equals d, so neither side gains further; the remaining six have an added q/4 in the containing side only. The simple change from the second-cost profile is precisely the difference between a covector vanishing on K and one that cuts K in half.
