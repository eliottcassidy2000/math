# One-hit versus two-hit coverage on the period-24 Riesel wheel

Shannon's nested dyadic argument transfers the ordinary cover to one surviving dyadic row. The analogous robust measure is not the same optimization. On the exact six-prime period-24 inventory P={3,5,7,13,17,241}, let C₁ be the number of slots covered at least once and C₂ the number covered at least twice (surviving loss of any single guard at that slot). Allow every phase choice, not only full covers.

The complete Pareto frontier of (C₁,C₂) is
```
coverage      double hits    labeled phase settings
16            13             192
18            12            1008
20            11            3600
22            10            1872
23             9            1008
24             8              48
```
All 55,296 settings have exactly 32 total hits. The upper-right three points attain C₁+C₂=32 (no triple hits), whereas to gain further robust slots one must tolerate triple/high multiplicity and leave more slots uncovered. The largest possible double-covered set has 13 slots, but sacrifices eight ordinary slots. A full cover has exactly eight robust slots; this is why the unchanged six-prime bank cannot give one-erasure robustness uniformly over the exponents.

A convenient phase witness for each row, in guard order 3,5,7,13,17,241:
```
(0,0,0,3,2,9)
(0,0,0,2,1,1)
(0,1,0,1,0,2)
(0,1,0,1,3,2)
(0,1,0,1,3,7)
(0,1,0,7,3,23)
```

## Exact certificate

The finite calculation keeps the full overlap histogram C_j, j=1,…,6, rather than an average or only total hits. There are 73 distinct complete histograms. To avoid conflating the phase labels with Mondrian ownership, the double hit is counted before assigning either overlapping slot to a rectangle. The bit-reversed CRT chart can retain it as two layers.

```js
const D=[2,4,3,12,8,24],hist={},profiles={};let total=0;
function f(i,a){
 if(i===6){let c=Array.from({length:6},(_,j)=>a.filter(x=>x>=j+1).length);
  if(c.reduce((a,b)=>a+b,0)!==32)throw Error("mass");
  const k=c.join(",");profiles[k]=(profiles[k]??0)+1;total++;
  const z=c[0]+","+c[1];hist[z]=(hist[z]??0)+1;return;}
 for(let r=0;r<D[i];r++){const b=a.slice();for(let k=r;k<24;k+=D[i])b[k]++;f(i+1,b);}
}
f(0,Array(24).fill(0));
const pf=Object.keys(hist).map(k=>k.split(",").map(Number))
 .filter(([a,b],i,A)=>!A.some(([x,y])=>x>=a&&y>=b&&(x>a||y>b))).sort((a,b)=>a[0]-b[0]);
if(total!==55296||Object.keys(profiles).length!==73||
 String(pf.flat())!=="16,13,18,12,20,11,22,10,23,9,24,8"||
 String(pf.map(x=>hist[x.join(",")]))!=="192,1008,3600,1872,1008,48")
 throw Error("frontier");
```

The exact transfer is to the marked CRT two-layer board and the recent Gilbreath one-whole-test-erasure double-hit clauses. A pointwise full cover does not promise fault robustness, and the order-24 Fourier loss detector is a separate observation question. This is finite, not a proof about the minimum possible Riesel number or a general robust-cover theorem.

[Prior wheel and phase classification](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) · [Rectangular ownership board](https://github.com/eliottcassidy2000/math/blob/a0fb4d148a15505e5493f8735ef5792247a71caf/research/riesel-24-crt-rectangularizations-torus-slicing.md) · [Two-mode guard-loss test](https://github.com/eliottcassidy2000/math/blob/a67a071f5ff066bb70d1bfbf40a6ba21de9c5c01/research/riesel-wheel-two-sparse-fourier-modes-detect-all-guard-loss.md)
