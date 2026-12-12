# Five prime switches account for every seed-dependent minimum guard

The 42 slowest size-198 gap-20 completions have the [seven-seed, two-deletion product](https://github.com/eliottcassidy2000/math/commit/2377e61911b2f45e44417db0c58a9d6a02dd2d53). Combine it with [the two-guard frontier](https://github.com/eliottcassidy2000/math/commit/c16b3eecfb3f9941dcf51680b540a7b503f1f61a) and [the weighted precursor calculation](https://github.com/eliottcassidy2000/math/commit/6ad22a7782549ad306b40a3d2f2e51c8eb0386d8). The two missing sites can be guarded separately, with just one constraint between them: use **different primes**. For the seven standard precursors, only five (site, prime) switches ever depend on the seed, across **all** primes greater than 89.

## Each missing site has its own prime list

Write D for the eight omitted coordinates of the precursor, and a,b for the two later deletions, in half-offsets. For each target site x define
```
G_D(x) = {p>89 prime : every y≠x in U with y≡x mod p belongs to D}.
```
Since |a−b|<89, the second missing site cannot affect the first site's guard list. A single added prime cannot cover both. The complete assignments of two effective guards are precisely (p,q) in G_D(a)×G_D(b) with p≠q, taking the unique corresponding residue for each site. In any finite menu of primes, their number is the product of the two list sizes minus the size of their intersection. Unused primes may take other harmless classes; this assignment count is **not** a CRT address count.

Through 131 the five site lists are independent of the seven seeds:

| Deleted site | Compatible guard primes 89 < p ≤ 131 |
|---:|---|
| 393 | 109 |
| 395 | 113, 131 |
| 422 | 107 |
| 425 | 97, 109 |
| 435 | 113, 131 |

This explains the exact first appearance table without mixing the 42 records: deleting 393 and 422 or 425 gives 109; deleting 395 and 435 gives 131, because both sites want 113; the other three choices give 113. Thus the counts 14, 21, 7 are the three groups of coordinate pairs, each lifted across all seven seeds.

## Complete list of seed-dependent exceptions

Outside the five rows below, a site–prime pair works for either all seven standard seeds or none. The only other congruent coordinate in U for each exceptional pair is shown, so the test amounts to asking whether the seed already omits that coordinate.

| Deleted site | Prime | Other coordinate | Standard seeds permitting it |
|---:|---:|---:|---|
| 395 | 173 | 222 | Only the exceptional seed |
| 395 | 193 | 588 | Only the exceptional seed |
| 422 | 307 | 729 | Only the core seed extended by 729 |
| 422 | 383 | 39 | Only the exceptional seed |
| 435 | 139 | 18 | All six core seeds, not the exceptional seed |

The six core seeds omit {18,140,288,402,414,567,617} plus one of {8,297,353,527,557,729}; the exceptional seed omits {39,222,288,402,414,527,588,617}. To certify completeness, test primes through 737 using just the congruent coordinates; no two sites of U collide at any larger prime.

For the two known alternate-precursor cases, the 89-wheel can omit 422 instead of 402 in the exceptional seed. The same product rule holds, now with missing a and 402. Its first possible terminal prime is 149. The replay independently verifies that no other 89-wheel precursor exists within any of the 42 omission masks. These are statements about guards in a residue model, not prime-tuple occurrences.

## Three archive connections

- [Kneser edge-pair dictionary](https://github.com/eliottcassidy2000/math/commit/1d25fa4459643bcb865c815168f3faa1d1865867): keeping both coordinates makes the incompatibility a diagonal deletion in a product rather than a correction to an unexplained total.
- [Graph edge-sum discriminants](https://github.com/eliottcassidy2000/math/commit/47b525bb9347e92a5ec64be7e5254a0c599e5fe8/01-canon/theorems/THM-2761-graph-edge-sum-discriminant-codegree-factorization-and-graceful-sign-gauge.md): looking only at coordinate collisions reduces seed dependence to the five literal differences in the table.
- [Tiling quotient buckets](https://github.com/eliottcassidy2000/math/commit/a61a03ea10bc5595dd0395610128b6428545cc0a): distinguish dependence on the coarse deletion pair from dependence on a representative seed. The first prime threshold factors through the pair, even though a later guard menu need not.

## Replay

Take [Hardy's envelope constants and helpers](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) up to `let U,all;` (excluding that line). Append:
```js
const U=Array.from({length:738},(_,i)=>i).filter(i=>force.every(([p,r])=>i%p!==r));

const H=[18,140,288,402,414,567,617];
const A=[...[8,297,353,527,557,729].map(t=>[...H,t]),[39,222,288,402,414,527,588,617]];
const alternate=[39,222,288,414,422,527,588,617], keys=s=>s.slice().sort((a,b)=>a-b).join();
const X=[393,395,422,425,435], P=Q.filter(p=>p>89);
const Gate=(D,x,p)=>U.every(y=>y===x||y%p!==x%p||D.includes(y));
const mask=(D)=>pack(D.map(v=>U.indexOf(v)));
const channels=[];
for(const x of X)for(const p of P){
 const s=A.reduce((k,D,i)=>k|(Gate(D,x,p)?1<<i:0),0);
 if(s&&s!==127)channels.push([x,p,s,U.filter(z=>z!==x&&z%p===x%p)]);
}
if(JSON.stringify(channels)!=="[[395,173,64,[222]],[395,193,64,[588]],[422,307,32,[729]],[422,383,64,[39]],[435,139,63,[18]]]")throw Error("exceptions");
const early=X.map(x=>P.filter(p=>p<=131&&Gate(A[0],x,p)));
if(JSON.stringify(early)!=="[[109],[113,131],[107],[97,109],[113,131]]")throw Error("early gate lists");
let ct=0;
for(const [i,D] of A.entries())for(const x of [393,395])for(const y of [422,425,435]){
 let Z=new Set([0n]);const T=[...D,x,y], target=mask(T);
 for(const p of Q.filter(p=>p>2&&p<=89)){
  const C=Array(p).fill(0n);for(const [i,u] of U.entries())C[u%p]|=1n<<BigInt(i);
  const V=C.filter(c=>!(c&~target));
  Z=new Set([...Z].flatMap(z=>V.map(v=>z|v)));
 }
 const expect=[mask(D)];if(i===6&&y===422)expect.push(mask(alternate));
 if(Z.size!==expect.length||expect.some(m=>!Z.has(m)))throw Error("base precursors");
 ct++;
}
if(ct!==42||P.find(p=>Gate(alternate,402,p))!==149)throw Error("alternate first");
console.log(early,channels,ct);
```
