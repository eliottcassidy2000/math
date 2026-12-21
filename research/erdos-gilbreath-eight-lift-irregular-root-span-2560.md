# An irregular placement cuts the 72-prime template span to 2,560

The [sharp cube placement](https://github.com/eliottcassidy2000/math/blob/23ab74c2cd3968ef11b6473338fd02d216f16888/research/euler-gilbreath-eight-lift-cube-grid.md) has span 3,778 in its class. Dropping the cube constraints gives this strictly shorter admissible placement of the same eight unit-scale, drift-five charts:

```
root      0   168   420   798   1092   1890   2268   2478
chart     2     0     1     3      4      6      7      5
```

Each chart occupies its nine required offsets within a span of 82. The eight charts are disjoint, and the 72 offsets occupy fewer than p residue classes for each prime p≤71. Larger primes cannot be exhausted by 72 marks. Thus the full span is **2,560**, not asserted optimal over arbitrary placements. I started from the cube and moved individual roots while preserving the complete wheel and disjoint windows; only the final table matters for the certificate.

An explicit root phase is **135727591549626736909671619 mod 557940830126698960967415390**. There are **1,754,726,400** admissible root phases modulo this primorial. Of the 1,209 omitted even offsets in the full span, the displayed phase already makes 962 composite by the base wheel (for starts above 71), leaving **247**, not 1,209, for fresh guards. Pair each remaining hole with a distinct prime greater than the span and assign the corresponding negative offset as the root residue there. None of those guard primes can obstruct a marked offset. This yields a template for 72 consecutive primes conditional on Dickson, not an observed prime run or an optimal guard count.

```js
const R=[168,420,0,798,1092,2478,1890,2268], P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const X=135727591549626736909671619n,M=557940830126698960967415390n;
const U=R.flatMap((r,j)=>[0,22,30,52,60,82,...Array.from({length:3},(_,i)=>10+30*i+2*(j>>i&1))].map(x=>x+r));
if(new Set(U).size!==72||Math.max(...U)!==2560||Math.min(...U)!==0)throw Error("placement");
const S=R.slice().sort((a,b)=>a-b);if(S.slice(1).some((v,i)=>v-S[i]<=82))throw Error("overlap");
let count=1n;
for(const p of P){
 if(U.some(u=>(X+BigInt(u))%BigInt(p)===0n))throw Error("forbidden phase");
 count*=BigInt(p-new Set(U.map(u=>u%p)).size);
}
const holes=Array.from({length:1281},(_,i)=>2*i).filter(i=>!U.includes(i));
const surviving=holes.filter(h=>P.every(p=>(X+BigInt(h))%BigInt(p)!==0n));
if(count!==1754726400n||M!==P.reduce((s,p)=>s*BigInt(p),1n)||holes.length!==1209||surviving.length!==247)throw Error("guard accounting");
```
