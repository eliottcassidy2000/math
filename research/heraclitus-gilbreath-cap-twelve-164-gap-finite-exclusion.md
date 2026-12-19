# No 164-gap cap-twelve prime window starts through 10^40

[Gauss's wheel bound](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md) gives 32 possible shapes for 164 successive gaps all at most 12. [Euler verified that all 32 are admissible at every prime](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md). The finite range is different: **none of these shapes has every marked entry prime at a starting prime at most 10^40**. Consequently there are at most 163 successive gaps in this range. This does not establish a 163-gap example.

Regenerate the 32 length-165 normalized offset arrays exactly with Gauss's pinned replay. No phase information need be carried from that calculation: for each shape independently, derive every allowed phase from its marked offsets. For a shape T choose starting residues not hitting −T mod p. Combine them by CRT, dropping a residue as soon as its least nonnegative representative exceeds the cutoff. If the modulus exceeds the cutoff, each retained residue is already a possible exact start and subsequent primes simply delete entries. This is an exact bounded enumeration: discarded least representatives cannot return under any further CRT lift.

All 32 arrays have span 1066. At every prime through 53 each shape has precisely one allowed phase (only four distinct CRT starts across all shapes through that wheel). Higher primes need not have unique phases. The final nonempty counts are tiny, and shape clearance primes are distributed as follows:

| Last needed prime | Shapes cleared |
|---:|---:|
| 137 | 6 |
| 139 | 12 |
| 149 | 10 |
| 151 | 3 |
| 157 | 1 |

The largest intermediate list for any shape has 907,700 entries. The sole shape reaching 157 has just one start surviving smaller primes:
`5770304990109773291973636202701836595637`.
Offset 82 gives a multiple of 157. This certifies that using primes only below 157 does not suffice for this bounded sieve. For starts above 157 any hit identifies a proper divisor, independently of spacing or interlopers. Every prime start at most 157 is covered separately by an exact short scan through 500: the longest run starting that early has 31 gaps, with start 127 and last prime 293, before the gap to 307.

## Replay appended to the pinned Gauss wheel code

The variable A below is the final normalized-run map in that code.
```js
const X=10n**40n, P=[];
for(let p=2;p<=500;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const count={};
let maxClass=0;
for(const T of A.values()){
 let R=[0n], M=1n;
 for(const p of P.filter(p=>p<=157)){
  const q=BigInt(p), blocked=new Uint8Array(p);
  for(const x of T)blocked[(p-x%p)%p]=1;
  const Z=[];
  for(let i=0;i<p&&BigInt(i)*M<=X;i++){
   const d=BigInt(i)*M;
   for(const r of R){
    const x=r+d;
    if(x<=X&&!blocked[Number(x%q)])Z.push(x);
   }
  }
  if(p===157){
   if(R.length!==1||R[0]!==5770304990109773291973636202701836595637n
      ||!T.includes(82)||(R[0]+82n)%157n!==0n)throw Error("last witness");
  }
  R=Z;M*=q;maxClass=Math.max(maxClass,R.length);
  if(!R.length){count[p]=(count[p]||0)+1;break;}
 }
 if(R.length)throw Error("uncleared shape");
}
if(JSON.stringify(count)!==JSON.stringify({137:6,139:12,149:10,151:3,157:1})
   ||maxClass!==907700)throw Error(JSON.stringify({count,maxClass}));
let early=0;
for(let i=0;i<P.length&&P[i]<=157;i++){
 let j=i; while(j+1<P.length&&P[j+1]-P[j]<=12)j++;
 if(j===P.length-1)throw Error("small prime run not terminated");
 early=Math.max(early,j-i);
}
if(early!==31)throw Error(early);
```

This changes a finite window-length bound, not the cap-twelve binary reset depth or the prime-2 conjecture. The 32 shapes remain admissible; Dickson would place actual extremizers beyond the finite exclusion.
