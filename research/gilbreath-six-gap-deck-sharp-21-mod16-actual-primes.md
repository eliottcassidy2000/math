# Six-gap directed decks fail at modulus sixteen on actual consecutive primes

The [five-gap classification and billion-prime census](https://github.com/eliottcassidy2000/math/blob/354470f5ccf52b1957a63435c477f3e12896e77c/research/fermat-selberg-gilbreath-five-gap-atomic-sidecar-wheel-cutoff-billion.md) found that a wheel-admissible five-gap collision changing the apex at precision 16 needs a peak half-gap of at least 51. Six gaps change the answer: **21 is sharp**, and both words are realized by consecutive primes with the same starting residue modulo **32**.

A summary consists of first and last half-gap, the multiset of directed adjacent pairs, and the full componentwise residue triangle modulo 16 (including the input). Apply D by taking integer absolute differences before reducing any row. The two words are
```
A = (3,21,3,21,19,21)
B = (3,21,19,21,3,21)
```
Their integer apices are 16 and 0, and their full residue triangles agree. The directed deck has the same one extra 3↔21 excursion and one 19↔21 excursion, traversed in different order. The three distinct symbols are not all congruent; the marked 21 stays put and the exchanged symbols 3,19 differ by 16. This is the mechanism absent from the five-gap threshold.

Independently checked by exact trial division of the entire span (including non-endpoint odds), the consecutive prime lists are
```
527667359663, 527667359669, 527667359711, 527667359717,
527667359759, 527667359797, 527667359839

328869263, 328869269, 328869311, 328869349,
328869391, 328869397, 328869439
```
Both first primes are 15 modulo 32, so the prime rows themselves also agree modulo 32 after aligning indices. Their apex difference here refers only to the specified interior five-fold half-gap array, not the left wall beginning at 2.

## Exhaustive lower certificate and uniqueness at the peak

Enumerate the 203 restricted-growth strings of length six, giving one representative of each partition of the input locations into symbols. For a chosen first word enumerate all second words on its same symbols and compare the two deck keys. This is complete because every symbol occurs in an adjacent pair. Quotient by swapping the two words, reversing both, and simultaneously renaming their symbols to give 58 distinct pairs. These operations preserve equality of residue triangles, the existence of different apices, and the two wheel tests.

For each pair give distinct positive values ≤21 to its symbols. The modulus condition in the input row can be enforced before completing an assignment. Check all subsequent rows as exact integers, and require the seven offsets to omit at least one residue modulo each of 3,5,7. That condition is necessary for a window of seven primes starting above seven, and these are the only possible odd wheel blockers for seven offsets. There are zero successes with peak ≤20, and one success with peak exactly 21 up to simultaneous reversal and pair exchange, namely the displayed pair.

Here is a compact exact replay. It also checks the thresholds 5,9,12,21,36 at moduli 2,4,8,16,32, with each bound witnessed in the wheel model; actual consecutive-prime realization is asserted above only for modulus 16.

```js
const L=6, pairs = new Set();
function words(n,k,p,emit){
 if(p.length===n){emit(p);return}
 for(let i=0;i<k;i++)words(n,k,[...p,i],emit)
}
const key=w=>[w[0],w.at(-1),...w.slice(1).map((x,i)=>10*w[i]+x).sort((a,b)=>a-b)].join("/");
function canon(a,b){
 const rev=x=>[...x].reverse();
 return [[a,b],[b,a],[rev(a),rev(b)],[rev(b),rev(a)]].map(([x,y])=>{
  const q=new Map;
  return [...x,...y].map(i=>{if(!q.has(i))q.set(i,q.size);return q.get(i)}).join("")
 }).sort()[0]
}
function first(A,k){
 if(A.length<L){for(let i=0;i<=k;i++)first([...A,i],Math.max(k,i+1));return}
 words(L,k,[A[0]],B=>{if(""+A!==""+B&&key(A)===key(B))pairs.add(canon(A,B))})
}
first([0],1);
if(pairs.size!==58)throw Error("pair types");
const tri=w=>{let t=[];while(w.length){t.push(w);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]))}return t};
const wheel=w=>[3,5,7].every(p=>{
 let s=0;const seen=new Set([0]);for(let x of w){s=(s+2*x)%p;seen.add(s)}
 return seen.size<p
});
for(const [M,H,wanted] of [[2,5,14],[4,9,23],[8,12,4],[16,21,1],[32,36,2]]){
 let count=0;
 for(const id of pairs){
  const [a,b]=[id.slice(0,L),id.slice(L)].map(x=>[...x].map(Number));
  const k=1+Math.max(...a),c=[];
  function assign(i){
   if(i<k){
    for(let v=1;v<=H;v++){
     if(c.includes(v)||a.some((x,j)=>x===i&&b[j]<i&&c[b[j]]%M!==v%M
                          ||b[j]===i&&x<i&&c[x]%M!==v%M))continue;
     c.push(v);assign(i+1);c.pop()
    }
    return
   }
   const u=a.map(j=>c[j]),v=b.map(j=>c[j]);
   const t=tri(u),s=tri(v);
   if(t.at(-1)[0]===s.at(-1)[0]||!t.every((r,i)=>r.every((x,j)=>x%M===s[i][j]%M)))return;
   if(!wheel(u)||!wheel(v))return;
   if(Math.max(...c)!==H)throw Error("lower counterexample");
   count++
  }
  assign(0)
 }
 if(count!==wanted)throw Error("peak census")
}
```

For the actual witness no search heuristic enters verification: test each listed prime and rule out every other odd integer between the first and last by trial division up to its integer square root. The result demonstrates a loss of named data from this deck, not a counterexample to Gilbreath's conjecture.
