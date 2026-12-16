# The 64-gap physical palette jumps at three letters, then plateaus

Use eight repeats of an eight-gap period and put one mark at the same position in each period. The filler and all marked alternatives are fixed positive integers **across prime wheels**. Each alternative may pick an independent starting residue. This extends the [two-letter height calculation](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md), and is distinct from the [one-wheel third-letter threshold](https://github.com/eliottcassidy2000/math/blob/70a8e0398dcb27308b859eb7035758f92114a27b/research/littlewood-gilbreath-one-mark-prime-wheel-third-amplitude-boundary.md).

| Distinct marked alternatives | Least possible largest gap across all primes |
|---|---:|
| 2 (previous result) | 215,040 |
| **3** | **570,570** |
| **4** | **570,570** |

At the new cap the filler is forced to **570,570**. Offsets 2 and 5 (zero-based) admit the four marks **232,890, 315,630, 435,750, 557,130**. They are the only two four-letter banks at this cap. There are 14 three-letter banks counting the offset and disregarding the ordering of the alternatives. A fifth letter is impossible at the cap. The extra cost of the third letter is in the **filler**, not the largest mark of the witness.

For the small-prime cutoff through 14, the exact three-letter cap is **5,670**, against 2,940 for two letters. Write all gaps in units of 210. If the largest gap is ≤27, the filler must include 11 or 13: otherwise the marked letters are all equal modulo 143, and cannot even form a pair below 28. The only possible fillers are 11, 22, 13, 26. For the first two the least three legal marks have maximum 27 and 28 respectively (residues 1 and 2 mod 13); for the latter pair the maxima are 30 and 27 respectively (residues 8 and 5 mod 11). Thus 27 units is necessary and attained.

## Why the all-prime calculation is exhaustive

The [local divisibility law](https://github.com/eliottcassidy2000/math/blob/31572beca74d54235ed58847438fe13b5838089d/research/gilbreath-one-mark-simultaneous-wheel-physical-gap-height.md) forces both the filler and every mark to be multiples of 210, because each of 2,3,5,7 is at most both the filler-run length threshold and repeat endpoint threshold. A 64-gap block has 65 vertices, so no prime greater than 65 can be covered. For each remaining prime, precompute the set of offsets at which a fixed residue pair (filler, mark) does not cover the wheel. Intersect these masks across all primes; for each filler and offset keep all positive eligible marks up to 2717 units. The replay enumerates **every** such filler and mark up to the exhibited height, not just the offsets of the two-letter minimizer. All rows with at least three marks are displayed in the expected output; each forces filler 2717. That proves the strict lower bound and the plateau simultaneously.

The starting residues can depend on the wheel and on the alternative. No claim is made about shared starts, adjacent blocks, or consecutive primes.

```js
const primes=[11,13,17,19,23,29,31,37,41,43,47,53,59,61],N=8192; const tables={}; for(const p of primes){const T=new Uint8Array(p*p);const seen=new Uint16Array(p);let stamp=0;for(let f=0;f<p;f++)for(let a=0;a<p;a++)for(let j=0;j<8;j++){stamp++;let z=0,ct=1;seen[0]=stamp;for(let i=0;i<64&&ct<p;i++){z=(z+(i%8===j?a:f))%p;if(seen[z]!==stamp){seen[z]=stamp;ct++;}}if(ct<p)T[f*p+a]|=1<<j;}tables[p]=T;}
const H=2717, rows=[];
for(let f=1;f<=H;f++){
 const V=Array.from({length:8},()=>[]);
 for(let a=1;a<=H;a++){
  let mask=255;
  for(const p of primes){mask&=tables[p][f%p*p+a%p];if(!mask)break;}
  for(let j=0;j<8;j++)if((mask>>j)&1)V[j].push(a);
 }
 for(let j=0;j<8;j++)if(V[j].length>=3)rows.push([f,j,V[j]]);
}
const expected=[
 [2717,0,[1503,1928,2075]], [2717,1,[1109,1503,2075]],
 [2717,2,[1109,1503,2075,2653]], [2717,3,[1109,1503,2075]],
 [2717,4,[1109,1503,2075]], [2717,5,[1109,1503,2075,2653]],
 [2717,6,[1109,1503,2075]], [2717,7,[1503,1928,2075]]
];
if(JSON.stringify(rows)!==JSON.stringify(expected))throw Error(rows);
for(const [f,j,V] of rows)for(const a of V)for(const p of [2,3,5,7,...primes]){
 let z=0;const S=new Set([0]);
 for(let i=0;i<64;i++){z=(z+210*(i%8===j?a:f))%p;S.add(z);}
 if(S.size===p)throw Error([p,f,a,j]);
}
```
