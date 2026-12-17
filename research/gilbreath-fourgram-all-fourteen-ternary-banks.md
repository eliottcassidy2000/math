# Fourteen optimal tie-aware banks for sharp Gilbreath four-grams

**PROVED in the prime-wheel model.** At pinned directed four-gram width 13, let a physical comparison of two named gaps report <, =, or >. Exactly **14** unordered banks of two named comparisons determine the first failure depth. Each contains the pair (5,9). Its other pair is one of

```
(4,8) (4,9) (5,7) (5,8) (6,8) (6,9) (7,8)
(7,10) (7,12) (8,9) (8,10) (8,11) (8,12) (9,11)
```

This complements [the classification of ten directed strict-bit banks](https://github.com/eliottcassidy2000/math/blob/749e1edae8da9a8173f5730497810b19e6751516/research/hardy-gilbreath-fourgram-all-ten-optimal-strict-comparison-banks.md). Those ten collapse to nine distinct physical address banks after forgetting orientation. Keeping equality adds five physical banks: second address (6,9), (7,8), (7,12), (8,10), or (9,11). It does not reduce the read count below two.

## Lower and upper bounds

Two common-wheel records, at physical spans 182 and 242, certify the entire lower bound, not just the cardinality. The span-242 record is a swap of two gaps strictly larger than every other gap, so only (5,9) separates it. The span-182 record eliminates every second address except the fourteen above, and rejects (5,9) alone. The replay checks both words against all prime wheels: through 23 by explicit residues, beyond 23 because there are at most 28 occupied offset sites; doubled half-gaps handle 2.

For the upper bound, take the 12 marked patterns from the [gap-nine proof](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md). They are necessary even allowing each candidate its own wheel phase. At all fourteen candidate banks the measured addresses are among the first six value classes. If the sixth class is free, all other measured values are fixed and at most 16. All comparisons on x>16 are therefore represented by x=17, and any equality between corresponding tape entries at that representative persists throughout the ray (the terminal label is the same on both tapes). Screen x=1,…,16 by independent prime-wheel starts, and check the fixed cases separately. Every two-report coincidence forces the two tapes themselves to coincide. This proves the list without a height cap or testing any unbounded terminal values.

Append to the JavaScript proof linked above, where S is the 12-element marked-case list.

```js
const fixtures=[[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3],8,6],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]];
function record(w){return JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()])}
function depth(w){let d=0;while(w.length&&w[0]===1){++d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]))}return d}
const primes=[3,5,7,11,13,17,19,23];
const report=(W,[i,j])=>Math.sign(W[i]-W[j]);
function check(x){if(!x)throw Error("ternary replay")}
for(const [a,b,d,e] of fixtures){
 check(record(a)===record(b)&&depth(a)===d&&depth(b)===e&&d!==e);
 for(const p of primes){let s;const U=new Set([0]);for(const w of [a,b]){s=0;for(const t of w)U.add(s=(s+t)%p)}check(U.size<p)}
}
const obs=[];
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)obs.push([i,j]);
const survives=C=>fixtures.every(([a,b])=>C.some(c=>report(a,c)!==report(b,c)));
check(!obs.some(c=>survives([c])));
const candidates=[];
for(let i=0;i<obs.length;i++)for(let j=i+1;j<obs.length;j++)if(survives([obs[i],obs[j]]))candidates.push([obs[i],obs[j]]);
check(candidates.length===14);
for(const C of candidates)for(const {A,B,V} of S){
 check(C.flat().every(i=>A[i]<6&&B[i]<6));
 check(V.slice(0,5).every(v=>v!==null&&v<=16));
 const W=V.slice();
 const separatedOrSame=()=>C.some(c=>report(A.map(i=>W[i]),c)!==report(B.map(i=>W[i]),c))
   ||A.every((x,i)=>x===B[i]||W[x]===W[B[i]]);
 if(V[5]!==null){check(separatedOrSame());continue}
 W[5]=17;
 check(separatedOrSame());
 for(let x=1;x<=16;x++){
  W[5]=x;
  if(primes.every(p=>wheel(A,B,W,p,false)))check(separatedOrSame());
 }
}
```

This is about wheel-admissible tapes, not actual consecutive-prime realizations and not the conjecture anchored at 2.
