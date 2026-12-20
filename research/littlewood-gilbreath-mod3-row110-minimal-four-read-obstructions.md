# Fixing the endpoint and testing 3 does not make row 110 a pair problem

For the 262,144 actual half-gap prefix ending 3,681,151, keep the standard bands and parity, require the same overall endpoint, and test divisibility by **3** at every proposed prime mark. Four simultaneous permitted half-gap changes can alter the *integer row 110* even though every proper subset that preserves the endpoint leaves the row entirely unchanged. In this model these are minimal physical omission hyperedges of size four, not a statement about actual consecutive primes.

| Zero-based source sites | Old → new half-gaps | Row-110 differences |
|---|---|---|
| 149681,149683,149687,149689 | (5,7,74,3) → (3,9,72,5) | 149627: 0→2 |
| 149681,149683,149686,149687 | (5,7,3,74) → (3,9,5,72) | 149625: 1→3; 149627: 0→4; 149631: 1→3 |

In the first case the four changed cumulative odd positions are 2,010,673, 2,010,685, 2,010,877 and 2,010,883. In the second they are 2,010,673, 2,010,685 and 2,010,737. All pass the test at 3. Both paths are rejected by 5 at the shared displaced mark 2,010,685. The total shift is zero, so no other position beyond the edit changes.

Every edit is ±2 in gap units, hence any proper nonempty subset that is even eligible on endpoint totals must be an opposite-sign pair. The four such pairs on each listed support leave row 110 unchanged *even when evaluated without any wheel*. Thus omitting those four reads while reading every other true gap leaves a bad completion, and the outcome cannot be detected by the subfamily of two-read omissions. This strengthens the [independent-band triples](https://github.com/eliottcassidy2000/math/blob/f57ec75d873a02ee19cd5aa2dcdbd50d31c87fc0/research/fermat-gilbreath-row110-genuine-three-gap-product-obstruction.md) in endpoint/first-prime fidelity but does not contradict the [full 47-wheel's exact four-pair classification at row 110](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md). Erdős separately has a [full-47-wheel quartet at the earlier row 88](https://github.com/eliottcassidy2000/math/blob/304145bdb994dcb15ddb40dae2483c5a3bc95519/research/erdos-gilbreath-wheel47-last-pair-blind-row-88.md). The observer and the row deadline both matter.

## Exact local replay

A depth-110 cone is contained in the interval from 110 sites before the first edit through the last edit plus its unaltered right halo. Outside the changed columns two tapes agree pointwise by locality. The computation tests every endpoint-balanced proper subset as well as the full support.

```js
const N=262144,D=110,S=new Uint8Array(4100000),P=[];
for(let j=3;j<S.length&&P.length<=N;j+=2)if(!S[j]){P.push(j);for(let k=j*j;k<S.length;k+=2*j)S[k]=1}
if(P.length!==N+1 || P[N]!==3681151)throw Error("fixture");
const W=[[[149681,149683,149687,149689],[5,7,74,3],[3,9,72,5],[[149627,0,2]]],
         [[149681,149683,149686,149687],[5,7,3,74],[3,9,5,72],[[149625,1,3],[149627,0,4],[149631,1,3]]]];
function fold(a){for(let t=0;t<D;t++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a}
const band=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
for(const [I,O,U,F] of W){
 const start=I[0]-D,end=I.at(-1)+D+1;
 const raw=P.slice(start+1,end+1).map((v,j)=>(v-P[start+j])/2),cold=fold(raw);
 if(I.some((j,k)=>raw[j-start]!==O[k]||band(O[k])!==band(U[k])))throw Error("bad edit");
 let balanced=0,passing=0;
 for(let m=1;m<16;m++){
  const tape=raw.slice();let shift=0,positions=[];
  for(let j=I[0];j<=I.at(-1);j++){const k=I.indexOf(j);if(k>=0&&(m>>k&1)){tape[j-start]=U[k];shift+=2*(U[k]-O[k]);}if(shift)positions.push(P[j+1]+shift)}
  if(shift)continue;balanced++;
  const v=fold(tape),change=v.flatMap((x,j)=>x===cold[j]?[]:[[j+start,cold[j],x]]);
  if(positions.every(x=>x%3!==0))passing++;
  if(m<15&&change.length)throw Error("proper balanced subset");
  if(m===15&&(positions.some(x=>x%3===0)||positions.every(x=>x%5!==0)||JSON.stringify(change)!==JSON.stringify(F)))throw Error("full witness");
  if(m===15)console.log({I,positions,change,balanced,passing});
 }
}
```
