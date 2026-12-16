# Different Pascal masks clear mod 3 at the same first-hit address

This answers the [seminar two-mask question](https://app.slack.com/archives/C0CR5PHT4LR/p1797441938070349) in the nonwrapping dyadic Pascal family. The existing [two-block obstruction](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md) uses the same mask on both blocks. Allowing different masks creates exactly one kind of mod-3 escape with the same left offset: **one full mask and one alternating mask beginning with a mark**. This is a synthetic gap and admissibility construction, not a claim of a consecutive-prime realization.

## Classify the two physically marked masks

Let b≥4 be a power of two. The mask j+submasks(f) has a power-of-two number of ones and first marked position j. Suppose the filler C is a unit mod 3. Divide steps by C and call the marked step x. A block can avoid zero from some start only if:

- x=0 and the mask is full. Two or more unit filler steps, even separated by zero marked steps, already visit all three classes. A proper Pascal mask has at least b/2 filler cells.
- x=−1 and the mask is alternating. Each step is then nonzero. Two successive equal steps visit all three classes, so the signs must alternate.
- x=1 is impossible.

Two distinct marked steps must therefore be 0 and −1. The full mask has j=0. Matching the first marked address forces the alternating mask to use the even sites, also j=0. The normalized starting residue is then 2, since the first nonzero step is −1. Both blocks have return zero mod 3, so the same origin works for either order and for concatenation. If both masks must be proper, or if a prescribed letter is zero mod 3 (e.g. 3 in the original pair 1,3), there is no such unit-filler escape.

## Check the first hit on the mixed word, not only on each mask separately

Use positive gaps C+Ka on the first letter's marks, C+Kd on the second letter's marks, and C on filler cells. Use a full mask on one block and the even alternating mask on the other. For the first block alone, left differences up through depth b−1 are zero after depth 0 in the full case; in the alternating case they read Ka once and zero thereafter. The depth-b cone also sees the first mark of the second block. In the full-first order, its first difference leaves just the final possibly nonzero entry K|d−a|; it propagates to the left edge. In the alternating-first order, its first difference has b−1 copies of Ka followed by Kd; its second difference leaves the same value K|d−a|. This proves the exact depth-b first hit for any threshold between C+Ka and K|d−a|, including the lower endpoint but excluding the upper. It does not assert a mixed-mask operator intertwining for arbitrary tapes.

At b=8, a=1, d=5, choose **C=10, K=40**, alternating first. The gaps are (50,10) repeated four times, then eight 210s. Threshold 50 has exact left reads
```
50, 40, 0, 0, 0, 0, 0, 0, 160.
```
The offset set of all seventeen addresses misses a residue at every prime. For primes 2,3,5,7,11,13,17 one common integer start is **23279**; primes bigger than 17 cannot be filled by seventeen addresses. This gives full tuple admissibility, not just the mod-3 condition. Among positive even C,K with 3∤C, those fixed source letters, a common left offset and first exceedance at depth eight over threshold C+K, **210 is the exact minimum largest gap**, attained by this unique layout. If full comes first, the sharp minimum is 490 with C=140, K=70 and common small-wheel start 331.

## Exact finite replay

```js
const P=[2,3,5,7,11,13,17];
function gaps(C,K,altFirst){
 return Array.from({length:16},(_,i)=>i<8?(altFirst&&i%2?C:C+K):(!altFirst&&i%2?C:C+5*K));
}
function left(A){
 let r=[];while(A.length){r.push(A[0]);A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}
 return r;
}
function offsets(g){let a=[0];for(const v of g)a.push(a.at(-1)+v);return a;}
for(const [C,K,s,start,expected] of [
 [10,40,1,23279,[50,40,0,0,0,0,0,0,160]],
 [140,70,0,331,[210,0,0,0,0,0,0,0,280]]
]){
 const g=gaps(C,K,s), a=offsets(g);
 if(String(left(g).slice(0,9))!==String(expected)||P.some(p=>a.some(x=>(x+start)%p===0)))throw Error('witness');
}
const opt=[];
for(const s of [0,1]){
 let best=490,R=[];
 for(let C=2;C+10<=best;C+=2)for(let K=2;C+5*K<=best;K+=2){
  if(C%3===0)continue;
  const g=gaps(C,K,s);if(left(g).findIndex(v=>v>C+K)!==8)continue;
  const a=offsets(g);if(P.some(p=>new Set(a.map(v=>v%p)).size===p))continue;
  if(C+5*K<best){best=C+5*K;R=[];}
  R.push([C,K]);
 }
 opt.push([best,R]);
}
if(JSON.stringify(opt)!=="[[490,[[140,70]]],[210,[[10,40]]]]")throw Error(JSON.stringify(opt));
```
