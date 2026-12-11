# Three local pairs per batch, and the short-range parity law

[Euclid's two-pair formula](https://github.com/eliottcassidy2000/math/commit/547274410c2a46b9f96e6fcd9cc23e0d8c4d731c) and [Neményi's short-arc fixed batches](https://github.com/eliottcassidy2000/math/commit/6ac7c9a584a3a8460971c5ab1f46c0521e9b89f6) concern the balanced repair-cycle quotient. Each query tests membership in a cyclic interval of at most w repair positions. There are no new faults. A batch contains b simultaneous queries of the same range. Suppose the remaining batches can handle B candidates: for the recursion assume as induction hypothesis an upper bound B for arbitrary sets and an attaining strategy for contiguous sets. The bounds below are valid even for noncontiguous incoming sets, and the constructions have only contiguous outgoing sets.

**Exact batch capacity:**

- For any b≥2 and w≤B: B+bw.
- For any b≥2 and B≤w≤2B: (b+1)B+floor(b/2)(w−B).
- For b=3 and 2B≤w≤3B: 3B+w.
- For any b≥2 and w≥3B: 2bB. (The two-query case already saturates at 2B.)

Thus for three queries the exact recurrence from B=1 is B+3w if w≤B, min(6B,3B+w) otherwise. In particular at range 5 its capacities are 1,6,21,36,…: 17 repairs need two batches, rather than three with two queries per batch. The full middle range 2B<w<3B for b≥4 is not claimed here.

## General short-range upper bound

Compress to the cyclic order of the candidates; this can only reduce the number of carriers inside an allowed interval. Each membership word has at most B candidates. The empty word accounts for at most B and total incidence is at most bw, proving the first bound.

For B≤w≤2B count N candidates and let X be the number in singleton membership words. If b is even, the incidence inequality bw≥2(N−B)−X with X≤bB gives the desired bound. For odd b, if at least one singleton word is absent, X≤(b−1)B gives the same sharper expression with floor(b/2), using w−B≤B. If the empty word is absent, use bw≥2N−X instead, which is stronger than needed in this range.

It remains that b is odd and both empty and all singleton words occur. Cut the circle at an empty candidate. Order the intervals by their private singleton positions. An interval cannot cross another interval's singleton, so only consecutive intervals can overlap, and no three overlap. Use the even-indexed intervals as a vertex cover of the path of possible overlaps. For singleton sizes s_i, the combined mass of overlaps is at most floor(b/2)w minus the sum of s_i on that cover. Adding back all singletons contributes at most ceil(b/2)B outside that cover. Adding at most B empty positions proves the bound.

## Three queries at long intermediate range

If the empty word is absent, incidence counting gives N≤3(w+B)/2≤w+3B when w≤3B. Otherwise cut at an empty candidate. There cannot be all three pair-only words among three linear intervals: if all pairs intersect they share a common point by the interval Helly property, and an increasing chain of active sets up to a common point followed by a decreasing chain can display at most two two-letter words. Therefore there is one interval belonging to every word of size at least two: at most two pairs need a common letter, and a triple contains everything. Outside that interval only the two other singleton words and the empty word can occur. Hence N≤w+3B.

For any b, there are at most 2b cyclic changes in the membership word, giving the eventual upper bound 2bB.

## Attainment with contiguous branches

Use an empty chunk of length B. For w≤B take b disjoint queried chunks of length w. In the next range divide the queries into floor(b/2) overlapping pairs, plus one leftover disjoint query if b is odd. Each pair has singleton chunks of size B and overlap w−B; the leftover also has size B. For b=3 and 2B≤w≤3B, instead arrange the five nonempty words as 1,12,2,23,3 with singleton chunks of size B and overlaps B and w−2B. The central interval has length w, and the outer two have length at most w. At w≥3B the analogous full chain of b singleton chunks and b−1 overlap chunks, all of size B, attains 2bB. These constructions fit inside the incoming candidate interval. Shorten the strip from one end for smaller lists. Each surviving branch is one contiguous chunk, so the constructions compose in adaptive batches.

## Exact finite replay

Enumerate all equal-range interval banks after compressing to full cyclic candidate sets. For b=2,…,5 and B=1,2 (also B=3 for b=3) this tests 45 settings, of which 42 fall inside the proved ranges. No mismatch. The final column is null outside those ranges. The full recursion is proved above and does not require compressed arcs to be realizable on sparse physical sets.

```js
console.log((()=>{
function solve(b,w,B,N){
 const opts=[0];for(let i=0;i<N;i++)for(let l=1;l<=w&&l<=N;l++){let m=0;for(let j=0;j<l;j++)m|=1<<((i+j)%N);opts.push(m);}
 if(N>28)return null;
 const walk=(lo,left,cells,bits)=>{
   if(cells.every(C=>C.length<=B))return bits;
   if(!left||cells.some(C=>C.length>B*(1<<left)))return null;
   for(let a=lo;a<opts.length;a++){const M=opts[a];let part=[],changed=false;for(const C of cells){let q=[],r=[];for(const c of C)((M>>c)&1?q:r).push(c);if(q.length&&r.length){part.push(q,r);changed=true;}else part.push(C);}if(!changed)continue;const ret=walk(a+1,left-1,part,[...bits,a]);if(ret)return ret;}
   return null;
 };
 return walk(0,b,[Array.from({length:N},(_,j)=>j)],[]);
}
const rows=[];for(let b=2;b<=5;b++)for(let B=1;B<=(b===3?3:2);B++)for(let w=1;w<=3*B;w++){
 let N=2*b*B;for(;N>B;N--)if(solve(b,w,B,N))break;const g=w<=B?B+b*w:w<=2*B?B+b*B+Math.floor(b/2)*(w-B):w>=3*B?2*b*B:b===3?3*B+w:null;if(g!==null&&N!==g)throw Error(JSON.stringify([b,B,w,N,g]));rows.push([b,B,w,N,g]);}
return rows;})())
```
