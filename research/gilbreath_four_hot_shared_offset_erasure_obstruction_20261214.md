# One shared unread offset breaks the four-hot depth-36 cutoff

Use the [four-hot 17/23 exchange](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) and [sparse Pascal audit distinctions](https://github.com/eliottcassidy2000/abstract-structures/commit/5de03d17317b35a3843e1d8e206587cb94958250). We keep the normalized gap word and its apex **unchanged**; an erasure removes the same named prime-offset slot from every wheel test. It does not delete a gap and does not perform a new fold. The setting is the residue model, not actual prime occurrence.

## Exact erasure price for a fixed word

For each exhausted prime p, partition the original offset slots into its nonempty residue classes C_(p,r). To erase every veto, an erasure set must include a whole class of each exhausted prime; every such union suffices. So the minimum number is
```
                 min_(r_p) | ∪_(exhausted p) C_(p,r_p) |.
```
Non-exhausted tests cannot become exhausted after deletions. At one erasure the exact criterion is a common slot in the intersection of all exhausted-prime singleton sets. Thus neither independently pricing the primes nor adding the minimum per-prime costs is valid in general. The union formulation also permits multiple-slot certificates and named protected slots.

For the published word exhausting exactly 17 and 23, the two singleton sets, in zero-based offset indexing, are
```
17: 8,11,20,23,24
23: 4,6,15,19,22,26,30,31,35
```
They are disjoint: retaining **both** vetoes rejects this word despite one shared erasure. Either one alone fails under a suitable erased slot. Two erasures suffice when both are present, for example {11,30}. Exactly 51 pairs work: 45 cross-singleton pairs and six involving an entire doubleton, namely {1,8}, {7,35}, {11,17}, {20,29}, {23,32}, {24,34}. For the five other published singleton-prime exhaustion witnesses, the exact erasure prices against their sole vetoes 3,5,7,11,13 are respectively 11,6,4,2,2. In particular a robust depth-36 wheel would need both 17 and 23 as well as the first five, based on these words alone.

## The shared-slot model nevertheless defeats *every* wheel at depth 36 and 37

Take the published fully admissible depth-35 predecessor
```
                    223215232212312232152322123101054010
```
and append 1. The resulting 37-gap word has apex 2, all digits ≤6 and four hot digits. Its only exhaustion is prime 13, and slot 37 is a singleton for that test. Removing exactly slot 37 passes **all** primes. Appending 3 once more gives a 38-gap word, still apex 2 with the same quota and only the same exhaustion; erasing slot 37 now removes an *interior* offset and again passes all primes. Thus the one-erasure depth cutoff, if taken over all primes in this model, is at least 38. The six old veto witnesses cannot certify otherwise. We do not claim an upper bound at 38.

There is still a local ancestry restriction. In any word whose visible offsets pass the old sufficient wheel, a bad depth-36 subcone must include the erased offset: otherwise its offsets form a translated subset of the visible offsets and all its tests pass. Thus every bad depth-36 ancestor of any later nonbinary cell must meet the same marked slot; its left end can be in at most 38 positions. This is a localization, not a proof of later cooling.

## Literal replay

```js
const words=[
"2200321020223014444030120222323200201",
"1202104040104016102212222010221232221",
"3401013212234312322125523221231012232",
"0123213123131321312321234345012321016",
"0123221231250543210123210212310101612",
"2152321232216521231012321021232101613",
"2232152322123122321523221231010540101",
"22321523221231223215232212310105401013"];
for(const w of words){
 let b=[...w].map(Number),s=[0];
 if(b.some(x=>x>6)||b.filter(x=>x>=4).length>4)throw Error(w);
 for(const x of b)s.push(s.at(-1)+x+1); // half-offsets; 2 is automatic for full offsets
 while(b.length>1)b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 if(b[0]<2)throw Error(w);
 const groups=[];
 for(const p of [3,5,7,11,13,17,19,23,29,31,37]){
  const C=Array.from({length:p},()=>[]);
  s.forEach((x,i)=>C[x%p].push(i));
  if(C.every(r=>r.length))groups.push([p,C]);
 }
 const ok=(i,j)=>groups.every(([p,C])=>C.some(B=>B.every(z=>z===i||z===j)));
 const singles=s.map((_,i)=>i).filter(i=>ok(i,-1));let pairs=0;
 for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)if(ok(i,j))pairs++;
 console.log(w.length,b[0],groups.map(([p,C])=>[p,Math.min(...C.map(x=>x.length)),C.filter(x=>x.length===1).flat()]),singles,pairs);
}
```
All the displayed words have at most 39 offset slots; primes above this cannot be exhausted. This is a finite marked-erasure construction on words, not evidence that the deleted-slot model describes genuine consecutive primes.
