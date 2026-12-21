# Gapped Hamming banks and all consecutive noisy horizons on the twisted 36-clock

Extend [Erdős's sharp four noisy horizons](https://github.com/eliottcassidy2000/math/blob/eabb2cad07006f44c3d008024564bd2a06d3ce09/research/erdos-twisted-rule90-one-site-sharp-noisy-horizons.md). One fixed site, known epoch and arbitrary initial F4 state throughout. Distinguish elapsed ticks from the number of reports actually read, and distinguish symbol faults from whole-probe faults.

## Gaps save reports

With distinct fixed ticks allowed to have gaps, the exact minimum report counts are **36 clean, 40 with one flagged erasure, 52 with one wrong symbol, and 56 with one wrong and one erased**. The consecutive counts are 36, 52, 60 and 72. These savings need not save elapsed time.

The cited seam proof gives four independent interleaves of a degree-nine binary-coefficient recurrence. Its binary nonzero states form one cycle of length 511, as checked below from the exact nine-bit update. The same holds for the row vectors of the observation forms: the update transpose also has order 511 and is irreducible (a proper invariant subspace for the original update would already contain its whole nonzero orbit; an invariant subspace for the transpose would give one for the original by annihilation). Thus each interleave offers each nonzero binary linear form in nine variables once per 511 ticks of that interleave. This is exactly the binary simplex readout, not an assertion that the arithmetic clock encodes arbitrary states in a small multiplier bank.

Any selected bank splits into four component codes. Their minimum distances must each reach d=2e+s+1, because an adversarial difference can live in one interleave. Binary and F4 distances agree by considering the two independent binary coordinates of a symbol. For d=1,2 the lower bounds per interleave are 9,10 by dimension and the Singleton bound. For d=3, a binary [L,9,3] code cannot have L≤12 by the single-error sphere packing bound, and for d=4 puncturing gives distance at least three and the same dimension, forcing L≥14. Achieve these with the nine independent forms, a single parity check, thirteen distinct nonzero four-bit check columns, and fourteen distinct extended-Hamming columns (each starts with a 1). The generator columns are nonzero distinct and thus occur as distinct physical ticks. The code below verifies both this condition and every binary codeword's minimum distance. The displayed gapped banks are constructions, not minimum-calendar-span claims among banks of those sizes.

## Exact formula for arbitrary fault counts with consecutive reads

In one interleave, let W(r) be the minimum weight of a cyclic length-r window in the single 511-bit maximal cycle. Its exact full-cycle weight is 256. For target distance d≥1, write d−1=256q+b with 0≤b≤255. The minimum number of consecutive reports from the full four-interleave clock is

    H(d) = 2044 q + 4 min{ r : W(r) ≥ b+1 }.

Every full rail period adds exactly 256 to every nonzero weight, and the shortest interleave controls the whole code. In particular H(d+256)=H(d)+2044 exactly. The integer replay yields H(5)=88, H(6)=92, H(7)=100, H(8)=108, H(256)=2044, H(257)=2080. The sharp uniform slope bound is

    0 ≤ H(d) − (511/64)d ≤ 4145/32.

Both constants are attained, the upper one at d≡98 mod 256. The lower bound also follows from the average window weight in a phase-uniform full cycle. This is a cycle over binary observation forms; the fault analysis does not improve or purport to recover any divisibility input of Selfridge's cover.

```js
const run=(w)=>((w>>1)|((((w>>7)^(w>>5)^(w>>1)^w)&1)<<8));
const weights=Array.from({length:512},()=>[Infinity,-1]);
let state=1, bits=[];
do {bits.push(state&1);state=run(state)} while(state!==1&&bits.length<512);
if(bits.length!==511||bits.reduce((a,b)=>a+b,0)!==256)throw Error('not a maximal cycle');
const z=[...bits,...bits], sums=[0];
for(const b of z)sums.push(sums.at(-1)+b);
for(let j=0;j<=511;j++)for(let i=0;i<511;i++){
 const w=sums[i+j]-sums[i];
 weights[j][0]=Math.min(weights[j][0],w);
 weights[j][1]=Math.max(weights[j][1],w);
}
for(let j=0;j<=511;j++)if(weights[511-j][0]+weights[j][1]!==256)throw Error('mirror defect');
const H=d=>4*(511*Math.floor((d-1)/256)+weights.findIndex(([l])=>l>=(d-1)%256+1));


const row=Array.from({length:9},(_,i)=>1<<i);
for(let j=9;j<511;j++)row.push(row[j-2]^row[j-4]^row[j-8]^row[j-9]);
if(new Set(row).size!==511)throw Error('forms not exhaustive');
function sparse(check,n,target){
 function ok(w){
  let a=0;for(let i=0;i<n;i++)if((w>>i)&1)a^=check[i];
  return a===0;
 }
 const b=[]; let best=n;
 const span=new Set([0]);
 for(let w=1;w<(1<<n);w++)if(ok(w)){
  let d=0;for(let v=w;v;v&=v-1)d++;
  best=Math.min(best,d);
  if(!span.has(w)){b.push(w);for(const v of [...span])span.add(v^w);}
 }
 if(b.length!==9||best!==target)throw Error('code checks');
 const slots=Array.from({length:n},(_,i)=>row.indexOf(b.reduce((v,w,j)=>v|(((w>>i)&1)<<j),0)));
 if(slots.includes(-1)||new Set(slots).size!==n)throw Error('clock shifts are not distinct');
 return slots;
}
const er=sparse(Array(10).fill(1),10,2);
const li=sparse(Array.from({length:13},(_,i)=>i+1),13,3);
const mix=sparse(Array.from({length:14},(_,i)=>i+16),14,4);

for(const [d,h] of [[1,36],[2,52],[3,60],[4,72],[5,88],[6,92],[7,100],[8,108],[256,2044],[257,2080]])
 if(H(d)!==h)throw Error('horizon');
const error=Array.from({length:256},(_,i)=>64*H(i+1)-511*(i+1));
if(Math.min(...error)!==0||Math.max(...error)!==8290||error[97]!==8290)throw Error('slope');
console.log({er,li,mix}); // rail slots, use physical ticks 4*j+r on rail r
```
