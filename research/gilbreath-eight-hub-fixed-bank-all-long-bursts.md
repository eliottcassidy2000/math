# Ring-bit fixed banks: full bundles are optimal for every one-lane burst

[Euclid's first fixed-bank jump](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f) asks what happens beyond one extra erased site in the winding-ring readout. The whole interval from one to two lanes is governed by one cyclic window inequality.

Use B bundles with m columns each, lane length L=Bm and physical period 4L. In column j, the two antipodal pairs start at j and j+L. A bundle consists of the columns in one residue class modulo B. As in [the minimum-menu theorem](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03), the sector distance is the sum, over the bundles, of the minimum number of un-erased read pairs in a column. One fixed bank is selected before the location of the erased interval.

**Theorem.** For a contiguous burst of L+r sites, 0 ≤ r < B, and distance 1 ≤ d ≤ B−r, the smallest fixed bank for m ≥ 2 has
```
4m ceil(Bd/(B-r)) probes.
```
For m ≥ 3, all minimum banks read both pairs in every column of each selected bundle, and no other probes. In fact every successful bank containing a partial usable bundle costs at least m−2 additional *pairs* when m ≥ 3. For m=1 the optimal size instead is 2 ceil(2Bd/(B−r)) probes.

On the eight-hub board (B,m)=(8,4), the distance-three fixed costs at burst lengths 32–37 are **48, 64, 64, 80, 96, 128**; there is no distance-three bank at length 38. At those six lengths the numbers of minimum banks are **56, 70, 2, 8, 4, 1**. This is the eight-hub readout model; it does not exclude actual cap-18 height-six runs or replace the newer [row-86 ancestry](https://github.com/eliottcassidy2000/math/commit/31bd3ab96cd2993cb9fcfe6a957a088e537854e9).

## Lower bound by counting start phases separately

Charge in pairs (two physical probes). Throw away incomplete pairs, and any bundle with an unread column: they can contribute no distance. A full bundle has cost 2m. A partial usable bundle has z double-read columns, 0 ≤ z < m, so costs m+z.

The burst starts reduce modulo 2L. At a fixed start residue s modulo B there are 2m starts. The burst hits both pairs in one column of each of the r consecutive bundles s,…,s+r−1, and those bundles contribute nothing. In the remaining cyclic g-window, g=B−r, full bundles contribute to all 2m starts. A partial bundle contributes at most z+1 of these 2m starts. To see this, its m−z single-read columns each have a chosen weak point modulo 2L that the burst must avoid. These points lie in one residue modulo B. There is at most one intervening gap large enough to accommodate a burst, since the burst is at least half the circle. On cutting at that gap the occupied span is at least B(m−z−1). Thus the candidate starts form an interval of length at most B(z+1)−r, giving at most z+1 starts in any one residue modulo B. The double-hit conditions can only reduce the count.

Give a full bundle credit 2m, a partial bundle credit z+1, and an absent one zero. Summing the distance requirement over the 2m phases of each start residue shows that **every g-window must have credit at least 2md**. Write W for total credit, P for the number of partial bundles, and T=2m ceil(Bd/g) for the claimed optimal pair count. Summing over all windows gives W ≥ 2m Bd/g > T−2m. Since W is integral, W ≥ T−2m+1. Pair cost is W+(m−1)P.

* If P≥3 and m≥2, the cost is at least T+m−2.
* If P≤2 and every g-window already contains d full bundles, averaging forces at least ceil(Bd/g) full bundles. Any partial bundle costs extra.
* Otherwise some g-window contains at most d−1 full bundles. It can qualify only with exactly two partial bundles each at maximal credit m. If there are F full bundles, W=2m(F+1), hence W≥T by rounding. The cost is at least T+2(m−1).

These cases prove the lower bound and the partial-bank gap. Incomplete probes and unusable bundles add nonnegative cost. They cannot appear in a minimum bank, because deleting them would leave the same guarantee at a strictly smaller size.

## Construction and the one-column exception

For m≥2 take F=ceil(Bd/g) full bundles spaced by the periodic mechanical word with bits floor((i+1)F/B)−floor(iF/B). Every g-window contains at least floor(gF/B)≥d selected bundles, by telescoping. The theorem shows that for m≥3 the *entire family* of minimum fixed banks is the set of F-subsets whose cyclic g-windows have at least d selected bundles.

For m=1 each individual pair survives in a single g-interval of reduced starts modulo 2B. The 2B pairs are in bijection with the possible first starts of those intervals: in one-column form the chosen point x is avoided at exactly the starts x+1 through x+g modulo 2B. Distance at a start is the number of surviving chosen pairs (one column per bundle). Therefore summing coverage requires at least ceil(2Bd/g) pairs, and the same mechanical-word construction on the 2B interval starts attains it. For example B=3, r=1, d=1 needs three pairs instead of two full bundles.

## Archive checks and replay

- [First-jump paired starts](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f): using all 2m phases in a residue rather than just two keeps the location of the killed window. The distance-three 48→64 entry is recovered.
- [The four-route winding menu](https://github.com/eliottcassidy2000/math/commit/541afef2db933bb6c54b8593831e993d66273e29) distinguishes capacity from phase alignment around the square. The theorem only uses capacity as a lower bound, then uses full bundles to eliminate the phase obstruction. At B=4, m=8, r=2 and d=2 it recovers 128 probes for one bank.
- [The minimum-size adaptive menus](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03) use one pair in every column of a selected bundle. At burst 33 they attain 24 probes per bank with 13 banks; the theorem asks for a single bank and instead gives 64.

Literal replay checks 416,256 fixed-bank/burst combinations and 40,960 partial-bundle phase bounds. In the returned counts the row is r and entries are indexed by d=1,...,8−r.

```js
console.log((() => {
function audit(B,m){
const L=B*m,short=2*L,long=4*L;
const cut=(n,t,x)=>(x-t+long)%long<n;
let checks=0, counts=[];
const measure=(banks,n,t)=>banks.reduce((dist,mask,a)=>{
 if(mask===null)return dist;
 let yes=true;
 for(let j=0;j<m&&yes;j++){
  const x=a+B*j,flag=(mask>>>(2*j))&3;
  if(![0,1].some(k=>(flag>>>k&1)&&!cut(n,t,x+L*k)&&!cut(n,t,x+L*k+short)))yes=false;
 }
 return dist+Number(yes);
},0);
for(let r=0;r<B;r++){
 const row=[];
 for(let d=1;d<=B-r;d++){
  const f=Math.ceil(B*d/(B-r)), full=(1<<(2*m))-1;
  let count=0;
  for(let mask=0;mask<1<<B;mask++){
   const k=Array.from({length:B},(_,i)=>(mask>>>i)&1).reduce((x,y)=>x+y,0);
   if(k>f)continue;
   const a=Array.from({length:B},(_,i)=>(mask>>>i)&1?full:null);
   let min=Infinity;
   for(let t=0;t<short;t++){min=Math.min(min,measure(a,L+r,t));checks++;}
   if(min<d)continue;
   if(k<f)throw Error("lower full");
   count++;
  }
  if(!count)throw Error("construction");
  row.push(count);
 }
 counts.push(row);
}
let residueChecks=0;
for(let a=0;a<B;a++)for(let mask=1;mask<1<<(2*m);mask++){
 const nc=Array.from({length:m},(_,j)=>(mask>>>(2*j))&3);
 if(nc.includes(0)||nc.every(x=>x===3))continue;
 const z=nc.filter(x=>x===3).length;
 const a0=Array(B).fill(null);a0[a]=mask;
 for(let r=0;r<B;r++)for(let s=0;s<B;s++){
  let hit=0;for(let k=0;k<2*m;k++)hit+=measure(a0,L+r,s+B*k);
  const dead=(a-s+B)%B<r;
  if(hit>(dead?0:z+1))throw Error("residue bound");
  residueChecks++;
 }
}
return {counts,checks,residueChecks};
}
return audit(8,4);
})());
```
