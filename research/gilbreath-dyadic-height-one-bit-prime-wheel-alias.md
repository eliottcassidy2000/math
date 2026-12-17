# Same dyadic address and wheel data, opposite height-1/3 readouts

This answers the extra-read question for interior Gilbreath cones, not the open boundary from the prime 3. Use half-gaps between consecutive odd primes, and apply ordinary adjacent absolute differences. Depth 4 is dyadic.

The precise extra read is the XOR of the Lucas-selected second-bit borrows, stored at the apex address (i,d). In the notation of the [Rule 90 borrow register](gilbreath_rule90_borrow_and_tournament_edge_register_20261214.md), bit 1 of the apex equals the XOR of bit 1 of the two end half-gaps and that one named borrow checksum. The endpoints therefore supply the common calibration; the checksum distinguishes 1 from 3. With heights unbounded it distinguishes these residues modulo 4, not all heights. Because the register is already a binary tape, the marked one-arc tournament compiler in that note can encode any finite bank of apex-addressed checks without merging the addresses.

## Actual consecutive-prime aliases

| start prime | successive half-gaps | depth-four apex |
|---:|---|---:|
| 1,468,799 | 1,3,35,6,4 | 3 |
| 2,284,949 | 1,3,3,38,4 | 1 |

Both windows have exact end half-gaps (1,4), total half-span 49, and all five half-gap residues agree mod 32. Their endpoint bit-1 calibration is 0; the borrow XORs are 1 and 0. They are different interior addresses and are not counterexamples to the original wall. The collapse is a counterexample to decoding height from endpoint values, span and a complete mod-32 input word alone.

The corresponding offsets are (0,2,8,78,90,98) and (0,2,8,14,90,98). Not just each pattern but the **union** is admissible: at 2 all offsets are even; at 3, 5, 7 it leaves 1, 1, 3 allowable start residues respectively; larger primes have more residues than the seven offsets. Thus for every finite wheel the two templates pass at a common start residue, by CRT. This does not assert simultaneous primality or consecutiveness on that progression. Consecutiveness is proved separately for the two exhibited starts. The distinction matters: one wheel can remove specific start residues, but cannot universally veto either template by residue coverage.
 
## Replay

```js
function prime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true;}
function step(t){return t.slice(0,-1).map((x,i)=>Math.abs(x-t[i+1]));}
const a=[1,3,35,6,4], b=[1,3,3,38,4];
for(const [start,g,want] of [[1468799,a,3],[2284949,b,1]]){
 let offsets=[0],t=g;
 for(const h of g)offsets.push(offsets.at(-1)+2*h);
 const actual=Array.from({length:99},(_,i)=>i).filter(i=>prime(start+i));
 if(String(actual)!==String(offsets))throw Error("not consecutive");
 let check=0;
 for(let j=0;j<4;j++){
  const m=3-j;
  for(let i=0;i<=m;i++)if((i&m)===i){
   const x=t[i], y=t[i+1];
   check^=+(((x^y)&1)!==0 && Math.max(x,y)%2===0);
  }
  t=step(t);
 }
 if(t[0]!==want || ((want>>1)&1)!==check)throw Error("apex");
}
if(a.some((v,i)=>(v-b[i])%32)||a.reduce((v,w)=>v+w)!==b.reduce((v,w)=>v+w))throw Error("alias");
const U=[0,2,8,14,78,90,98];
for(const p of [2,3,5,7])if(new Set(U.map(x=>x%p)).size===p)throw Error("wheel");
```
