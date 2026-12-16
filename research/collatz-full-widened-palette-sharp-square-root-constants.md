# Sharp square-root constants for the full centered read palette

On either widened rail of the first centered layout, the following are the sharp leading constants for R/sqrt(m_min) on infinitely many large roots, allowing any fixed finite multiplicity of each profile and enough genuine widening first.

| Common wrap cap | Full normalized raw palette | Full flip-support palette |
|---|---:|---:|
| 3 | sqrt(468/121), 43 profiles | sqrt(36/11), 11 masks including zero |
| 30 | sqrt(3744/121), 387 profiles | sqrt(336/11), 31 masks including zero |

For raw profiles up to a known fixed complement per query, the counts are 43 and 374 respectively; the constants do not change. “Sharp leading” means constants arbitrarily close from above are attainable, and any smaller fixed constant is eventually impossible. This is not a claim of attaining the exact leading value with zero additive error, nor the optimum aperture for a small decoder that chooses only part of the palette.

## Proof

At the centered phase θ=jρ_i, bit i of the normalized lower history toggles when its strip begins and bit i+10 of the upper history toggles when it ends. All beginnings precede all endings. Beginnings occur in decreasing order of j, endings in increasing order of j, with ties toggled together. Start at the zero word and sweep phases in increasing order. Every newly visited word or flip mask can be labelled by its first possible θ; it includes the open chamber right after the boundary, not an isolated endpoint. A rational θ in any wide chamber can approach its left endpoint from above, and an interior offset in any narrow chamber has limiting slope exactly θ.

The largest first slope is necessary: a square of radius R cannot read a product greater than R². It is sufficient arbitrarily closely by the [simultaneous square-root lift for the full centered palette](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md); use one representative interval nearest its first slope for each requested profile and balance the rational factors with spare room. The [independent raw-profile census](https://github.com/eliottcassidy2000/abstract-structures/blob/999536af255072755d9345014bee507503a45c35/concepts/curvature-and-duality/collatz-widened-rooted-layout-three-wrap-square-root-lift.md) has the same raw counts. The [all-distance incidence lift](https://github.com/eliottcassidy2000/math/blob/f9cb60cc62dad2588e38e234662c10bf391ad491/research/collatz-widened-30-wrap-absolute-all-distances.md) needs only masks and therefore has no raw-palette requirement.

At cap three, normalized words 685757 and 718525 (bit i lower, i+10 upper) first appear at 468/121; for masks, only 512 first appears at the maximal first slope 36/11. At cap thirty, word 1045468 first appears at 3744/121 (representative 3107 up to complement); masks 258 and 386 both first appear at 336/11. Widening preserves the ordered sweep and the minimum table order is asymptotic to the common shifted root, so both rails have the same sharp constants.

```js
function census(W,mode){
 const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]],D=242,B=new Map(),all=(1<<20)-1;
 for(let i=0;i<10;i++)for(let j=1;j<=W;j++){const t=j*T[i][0]*D/T[i][1];if(t>=(W+1)*D)continue;const a=B.get(t)||[];a.push([j,i]);B.set(t,a);}
 const first=new Map();let mask=0;
 function read(t){const m=mode===2?(mask^(mask>>10))&1023:mode===1?Math.min(mask,mask^all):mask;if(!first.has(m))first.set(m,t);}
 read(0);
 for(const [t,J] of [...B].sort((x,y)=>x[0]-y[0])){
  for(const [track,sgn] of [[0,-1],[10,1]]){J.sort((a,b)=>sgn*(a[0]-b[0]));
   for(let k=0;k<J.length;k++){const [j,i]=J[k];mask^=1<<(i+track);if(J[k+1]?.[0]!==j)read(t);}
  }
 }
 const last=Math.max(...first.values());return [first.size,last,[...first].filter(([m,t])=>t===last).map(([m])=>m)];
}
const expected=[[43,936],[43,936],[11,792],[387,7488],[374,7488],[31,7392]];
let i=0;for(const w of [3,30])for(const mode of [0,1,2]){
 const out=census(w,mode);if(out.slice(0,2).join()!==expected[i++].join())throw Error(out);
}
```
