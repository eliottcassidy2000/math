# A single universal slot-ten bit at sharp five-gram width

At width fifteen, take a positive integer half-gap tape with its first and last five gaps and directed five-gram multiset pinned. Assume each admissible candidate has an allowed start at every prime; the starts of two candidates need not agree. Then its first leading-one failure is determined by the record plus **one fixed bit of gap ten**:

```
return 1 if x mod 15 is 0, 2, 6, 10, or 14, except return 0 at x = 2.
```

This is not an ordered quantizer or a periodic read. It works without record-specific calibration. It improves the alphabet size, not the earlier [three- and four-bin ordered minima](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md).

## Proof

The [exact width-fifteen equality and literal first-hit screen](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md) leaves 22 templates with independent start residues. Only one template outcome for the two slot-ten values has both values pinned: the unordered pair {4,10}. Otherwise at least one value is pinned, and testing just the two local primes 3 and 5 on the remaining labels gives this necessary table:

| Pinned member | Free member mod 15 |
|---:|---:|
| 2 | 2 |
| 4 | 6 |
| 8 | 14 |
| 10 | 9 |
| 16 | 0 |

The screening assignments for the free labels can be different at the two primes: this table may keep extraneous possibilities, but cannot drop a genuine pair. The bit separates 4 from 10 and splits every row of the table. The free member in the first row is distinct from the pinned 2, because both positions carry different exact equality labels. That is the only finite exception the bit needs. If a record and the reported bit were compatible with two different failure depths, their two tapes would produce one of the ruled-out same-bit pairs. This proves sufficiency without bounding any half-gap.

**Sharpness.** Zero bits fail on the common-wheel (2,47) slot-ten witness. In fact no periodic function, with any number of outputs and any finite period, suffices. [Littlewood's displaced-gap family](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md) realizes slot values 2 and an arbitrarily large x congruent to 2 modulo the proposed period and 19#, with identical records and unequal failure depths. The obstruction also rules out an eventually periodic sensor whose only exceptions from its periodic reference are all above 2: take x past all exceptions, so it still collides with the unchanged value at 2. Thus a periodic reference plus finitely many corrections *must* correct the value 2. The construction does so with exactly one correction. No assertion of actual consecutive-prime occurrence follows.

The width-thirteen [nonmonotone slot-nine bit](https://github.com/eliottcassidy2000/math/blob/f52ccecf9a93871dea3a4c84689d0e2316faeddb/research/ramanujan-gilbreath-gap-nine-one-nonmonotone-bit.md) suggested coloring the values, not the bins. Three other inputs: [mixed-wheel circular decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md) suggested intersecting local necessary tables on the same candidate; [the apex-band conflict order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/apex-band-conflict-order.md) distinguishes a conflict graph from its ordered interval quotient; [the dyadic four-corner inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/dyadic-four-corner-periodic-inverse.md) retains an individual seam mark where a periodic read cannot, although its linear inverse does not transfer to absolute differences. Repeating the bit can protect against independent report faults, not erasure or corruption of the raw tenth gap itself.

## Exact replay

Run the [linked template replay](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md) through its definition of R, then use:

```js

function local(A,B,W,p,j,v){
 const t=W.map(x=>x===null?-1:x%p);t[j]=v%p;
 function mask(a){let s=0,m=1;for(let i of a){s=(s+t[i])%p;m|=1<<s;}return m;}
 const top=(1<<p)-1;
 function rec(i){if(i===t.length)return mask(A)!==top&&mask(B)!==top;
 if(t[i]>=0)return rec(i+1);for(let x=0;x<p;x++){t[i]=x;if(rec(i+1)){t[i]=-1;return true;}}t[i]=-1;return false;}
 return rec(0);
}
const by={2:[],4:[],8:[],10:[],16:[]},fixed=new Set;
for(const [A,B,V] of R){
 let [i,j]=[A[9],B[9]];
 if(i===j)throw Error("equal slot");
 if(V[i]!==null&&V[j]!==null){fixed.add([V[i],V[j]].sort((a,b)=>a-b).join(","));continue;}
 if(V[i]===null)[i,j]=[j,i];
 if(V[i]===null)throw Error("both free");
 for(let z=0;z<15;z++){if([3,5].every(p=>local(A,B,V,p,j,z))&&!by[V[i]].includes(z))by[V[i]].push(z);}
}
for(const k in by)by[k].sort((a,b)=>a-b);
if(JSON.stringify(by)!=='{"2":[2],"4":[6],"8":[14],"10":[9],"16":[0]}'||String([...fixed])!=="4,10")throw Error(JSON.stringify([by,[...fixed]]));
const bit=x=>+(x!==2&&[0,2,6,10,14].includes(x%15));
for(const k in by)for(const z of by[k])if(bit(+k)===bit(105+z))throw Error("free class");
if(bit(4)===bit(10))throw Error("fixed pair");
```
