# A joint CRT wheel for the nine prime/composite switches

The [nine-switch description](https://github.com/eliottcassidy2000/math/blob/94c7865a67aedcd4d0ac80bd856a7926c11162f1/research/weil-gilbreath-cap-seven-68-core-switch-pairs-and-clauses.md) gives ten groups indexed by (start phase, span). In each group, 60 offsets in the full window are compulsory, and each of nine pairs contributes exactly one more prime mark. [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/dfaf8cf22418e1aef6ec5976a39d9a3c852e3bb8/abstract-concepts/gilbreath-cap-seven-68-composite-switch-cover.md) asked for a joint wheel that records which of the unchosen switch marks have been proved composite, not only which obligatory primes remain possible.

Use two nine-bit masks: L marks lower switch offsets proved composite, H marks upper ones proved composite. This is a three-state register per pair until it encounters a conflict. Process primes 29 through 97, conditioned on the group's forced phase modulo 223092870. For each new prime and each possible start residue, discard hits to a compulsory mark, and record the actual lower and upper switch hits. Combine by bitwise OR. A state is impossible if L and H overlap or if no allowed choice selects the upper value at every L bit and the lower value at every H bit. A state with all nine bits resolved certifies compositeness of all nine omitted alternatives for its unique compatible word; other omitted offsets still require separate tests.

The figures are counts over complete **joint residue periods**, not over a height interval. Each row represents one orientation and its reflection, which has identical counts. “Shared only” checks the 60 compulsory offsets but not switch choices.

| Span | Shared only, through 97 | Compatible, through 97 | With nine certified omissions | Share removed beyond shared-only |
|---:|---:|---:|---:|---:|
| 588 | 1,164,860,448,111,360,000 | 268,200,317,617,089,832 | 5,812,894,544,371,000 | 76.98% |
| 592 | 755,672,168,487,075,840 | 164,859,460,617,193,958 | 3,856,720,834,718,100 | 78.18% |
| 596 | 1,471,518,785,777,040,000 | 358,691,399,162,210,220 | 6,991,398,486,890,492 | 75.62% |
| 600 | 823,154,828,979,732,480 | 182,637,161,633,973,546 | 4,138,478,862,711,368 | 77.81% |
| 632 | 1,891,380,753,250,560,000 | 410,258,409,827,026,762 | 3,693,833,319,237,792 | 78.31% |

The 632-span chamber already removes one of eight compatible-with-compulsory residues through 31; the four short spans remove none of six there. No chamber has all nine switch omissions certified through 47; by 67 all five span classes have such states. Even through 97, only about 0.90–2.34% of remaining residues resolve all nine switches. The two outcomes “no currently impossible switch assignment” and “all alternative offsets already composite” should not be substituted for one another.

## Exact replay

Group the 3,904 words by forced start and full span. For each group let `fixed` be the intersection of full prime offsets. Pair the other offsets by complementary membership over the group; encode each legal word as a 9-bit integer in `choices` with bit 1 meaning upper selected. For each prime the same mask can come from multiple residues; count that multiplicity. CRT gives independence of residue choices at distinct primes, so the counts multiply before states are merged.

```js
function joint(fixed,pairs,choices){
 const P=[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
 let D=new Map([[0,1n]]),base=1n;
 const cache=new Int8Array(1<<18).fill(-1),out=[];
 function legal(s){const a=s&511,b=s>>9;
  if((a&b)!==0)return false;
  if(cache[s]<0)cache[s]=+choices.some(x=>(x&a)===a&&!(x&b));
  return cache[s]>0;
 }
 for(const p of P){
  let U=new Map,g=0;
  for(let r=0;r<p;r++){
   if(fixed.some(x=>(x+r)%p===0))continue;g++;
   let s=0;
   for(let j=0;j<9;j++){
    if((r+pairs[j][0])%p===0)s|=1<<j;
    if((r+pairs[j][1])%p===0)s|=1<<(9+j);
   }
   U.set(s,(U.get(s)??0n)+1n);
  }
  base*=BigInt(g);const T=new Map;
  for(const [a,u] of D)for(const [b,v] of U){
   const s=a|b;if(legal(s))T.set(s,(T.get(s)??0n)+u*v);
  }
  let total=0n,allNine=0n;for(const [s,v] of T){
   total+=v;if(((s&511)|(s>>9))===511)allNine+=v;
  }
  D=T;out.push({p,states:D.size,base,total,allNine});
 }
 return out;
}
```

This improves the observer and the exact wheel density, **not** the finite-height exclusion at 10^23. A residue which has a legal assignment may still fail to produce primes, and a residue which certifies all nine alternate marks composite can still fail at other skipped sites.
