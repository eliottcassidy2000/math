# Prime 157 supplies the only four-menu singular-series interaction

The [80 sharp gap-16 residue words](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4) come in 40 reflected pairs. The [four-menu ledger](https://github.com/eliottcassidy2000/math/commit/a559aec53821c4dedab7a4187fee8fb4f232648b) shows the word shapes factor but their weights do not. There is just **one genuinely four-way correction** in a natural anchored parametrization. It comes entirely from prime 157 and is
```
215080376703359 / 215080427520000
```
at one menu configuration. Thus the exact model using all interactions of order at most three, calibrated on the anchor faces, gets 39 of the 40 weights exactly and overestimates the last by less than 2.37×10^−7 in relative terms. Nevertheless **no exact factorization into at-most-three-menu factors exists**. These are exact relative singular-series weights; no marked prime realization is asserted.

## Multiplicative differences

Index menu choices from zero in this order:
```
A: (12), (16)
B: (106,114,124), (102,114,124), (102,106,120), (106,114,120), (102,114,120)
C: (252), (256)
D: (532), (540)
```
The zero vector anchors the 95 common sites plus the zero choices. For a configuration v let T be its nonzero coordinates. Write v|U for retaining its choices just on U, setting others to zero. The anchored interaction is
```
I(v) = ∏_{U⊆T} W(v|U) ^ ((−1)^(|T|−|U|)),
W(v) = ∏_{p≤946} (p−number of marked residues mod p).
```
Multiplying I(v|U) over U⊆T returns W(v) by Boolean Möbius inversion. The same transform can be applied separately to each prime factor; all the normalizers of the singular series are common to the words because the cardinality and span are fixed. If a factor ignores a coordinate of T, terms paired across that coordinate cancel in the contrast. Consequently a nonunit I(v) at full support forbids an exact model built from arbitrary functions each of at most three menus. This is a statement about multiplicative factorization, not about the ranking order alone.

| Interaction order | Anchored terms | Nonunit terms |
|---:|---:|---:|
| 1 | 7 | 7 |
| 2 | 15 | 15 |
| 3 | 13 | 12 |
| 4 | 4 | 1 |

The four full-support corners choose B in {1,2,3,4}. On B=1,3,4 the full contrast is one at every prime. At B=2 the contrast is one at every prime except 157. This is checked by the exhaustive finite replay; primes above 946 give equal local weights for all sets and contribute no contrast.

## What prime 157 sees

The 95-site core fills 83 residue classes at 157. Outside the core, A contributes one extra residue iff A=1, C contributes one iff C=1, and D contributes one iff D=0. Menu B contributes two residues except when B=2, when it contributes one. The new residues from different menus are disjoint, so the exact number of unoccupied classes is
```
71 + 1[B=2] − A − C + D.
```
Thus **additive residue-count changes still produce a genuine four-way multiplicative interaction**, even with no cross-menu residue collision at this prime. Substitution into the alternating 16-corner product yields the ratio above. One calibrated third-order model plus this one corner factor is an exact compression; reflection needs no second copy because it preserves residue occupancies.

## Three archive links

- [Moving composite conductor prime profiles](https://github.com/eliottcassidy2000/math/commit/fd3960de7fce9bc96d76bf16598bb0612957f3ac) keep local primes separate rather than summarize by scale. Here that localization singles out 157 even though the total weight couples many primes.
- [Odd-block tournament Möbius replay](https://github.com/eliottcassidy2000/math/commit/94fd5b19e820541e4eb9980bb4e1004b620cc548) inverts a coarsened read on a different incidence poset. The Boolean cube here gives a multiplicative inverse with only signs.
- [Relative 23-adic clock and marked triples](https://github.com/eliottcassidy2000/math/commit/0281ff82965c36a9a677ae7642c6fc54c9099f3d) separates equality of a folded read from equality of its lifts. Here exact separability of the shapes, and even an additive local hole count, cannot certify separability of the prime weights.

## Replay

Copy just the declaration of the `words` array from the [80-word verifier](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4). Append this code. All ratios use BigInt, with no numerical logarithms in the test.
```js
const offsets=w=>{const a=[0];for(const x of w)a.push(a.at(-1)+2*Number(x));return a;};
const menus=[[[12],[16]],[[106,114,124],[102,114,124],[102,106,120],[106,114,120],[102,114,120]],[[252],[256]],[[532],[540]]];
const Hs=words.map(offsets).filter(s=>!s.some(x=>x%7===6));
const core=Hs[0].filter(x=>Hs.every(s=>s.includes(x)));
const pts=[];for(let a=0;a<2;a++)for(let b=0;b<5;b++)for(let c=0;c<2;c++)for(let d=0;d<2;d++)pts.push([a,b,c,d]);
const ps=[];for(let p=2;p<=946;p++)if(ps.every(q=>p%q))ps.push(p);
const holes=pts.map(v=>ps.map(p=>p-new Set([...core,...v.flatMap((j,i)=>menus[i][j])].map(x=>x%p)).size));
const id=v=>((v[0]*5+v[1])*2+v[2])*2+v[3];
const g=(a,b)=>b?g(b,a%b):a;
function intAt(v,k=null){
 let a=1n,b=1n;const support=v.flatMap((j,i)=>j?[i]:[]);
 for(let m=0;m<2**support.length;m++){
  const q=[0,0,0,0];let pos=0;
  for(let j=0;j<support.length;j++)if(m>>j&1){q[support[j]]=v[support[j]];pos++;}
  const h=holes[id(q)];const t=k===null?h.reduce((p,x)=>p*BigInt(x),1n):BigInt(h[k]);
  if((support.length-pos)%2)a*=t;else b*=t;
 }
 const d=g(a,b);return [b/d,a/d];
}

const key=s=>s.slice().sort((a,b)=>a-b).join(",");
const all=new Set(Hs.map(key));
if(core.length!==95||all.size!==40||
   pts.some(v=>!all.has(key([...core,...v.flatMap((j,i)=>menus[i][j])]))))throw Error("menu bank");
if(holes.some(r=>r.some(x=>x<=0)))throw Error("positivity");
const counts=[0,0,0,0,0], tot=[0,0,0,0,0], critical=[];
for(const v of pts){const n=v.filter(Boolean).length,f=intAt(v);tot[n]++;
 if(f[0]!==f[1])counts[n]++;
 if(n===4)for(let k=0;k<ps.length;k++){
   const z=intAt(v,k);if(z[0]!==z[1])critical.push([v,ps[k],z.map(String)]);
 }
 if(n===4&&v[1]===2&&f.map(String).join()!=="215080376703359,215080427520000")throw Error("ratio");
}
if(tot.join()!=="1,7,15,13,4"||counts.join()!=="1,7,15,12,1"||
   JSON.stringify(critical)!=='[[[1,2,1,1],157,["215080376703359","215080427520000"]]]')throw Error("interactions");
if(pts.some((v,i)=>holes[i][ps.indexOf(157)]!==71+Number(v[1]===2)-v[0]-v[2]+v[3]))throw Error("holes at 157");

```
