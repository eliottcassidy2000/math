# Two same-start Gilbreath hulls: sharp noisy OR pooling

[Riemann's CRT construction](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/research/gilbreath-756-776-sharp-347-universal-mask-cap.md) realizes every late-divisibility mask for the 756/776 hulls at a common start and with the early through-199 phase fixed. [Euclid's singleton bound](https://github.com/eliottcassidy2000/math/blob/381dd7877d146fd16693fdad22e6e06dedb47ac9/research/gilbreath-hulls-756-776-terminal-bank-no-crt-transfer.md) forces 30 individually queried addresses to reproduce the full sieve. Keep **all** 30 source values, but change what a report says: for a specified subset S return whether gcd(Q, product(n+s : s in S)) > 1, with Q the product of the late sieve primes. Products can be computed modulo Q. A report is OR of the corresponding hits. A positive does not assert any particular offset; a negative is not a primality certificate.

Let A={246,756} and B={266,776} be the exclusive positions, C the 26 common positions. We want the two rejection bits for A∪C and B∪C, respectively, not the full 30-bit mask. All tests fixed in advance. No repeated subset. With t wrong reports and e marked erasures the requisite cross-answer Hamming distance is d=2t+e+1 (split any remaining discrepancies between the two possible true words for necessity). For 1≤d≤27 the sharp numbers of pooled reports are **2 at d=1**, and **2d+1 for d≥2**. If repeated subsets are allowed, exactly **2d** suffice. Thus one wrong report with no repeated subset costs exactly **7**, while one marked report erasure costs **5**.

**Lower bound.** Compare the exact hit sets B and B∪{a} for a∈A: at least d tests must avoid all of B and contain a. Likewise at least d must avoid all of A and contain a chosen b∈B. These two classes are disjoint. If only 2d tests exist, each class has exactly d. Repeating the comparisons for the other exclusive sites forces every first-class test to contain all A and every second-class test all B. Now compare A and A∪{c} for each common c: only a second-class test can distinguish them, so all second-class tests contain all C. The reverse comparison with B forces all first-class tests to contain all C, too. Hence equality at 2d repeats the two hulls; impossible for d≥2 without repetition. The same-start comparisons needed for this lower bound, and the empty/singleton witnesses, are already realized using late primes 211, 223, 227, with other late classes chosen to miss the union. Exact replay checks these sparse masks without using the whole-mask census. Choose the start sufficiently large that a divisor is proper.

**Upper bound.** For each hull use its full pool and d−1 pools omitting one distinct common site each; add one common-only pool if d≥2. For a mask with no common hit, the two groups of d reports each give a constant hull-exclusive bit and the common-only report is zero. A mask with a common hit has at most one zero per hull group and gets a one on the common-only report. Accordingly it is distance at least d from every wrong-label no-common-hit word (at least d−1 in a group whose exclusive hit is absent, plus the common report). If d=1, just read the two hulls. Repeated full hull pools achieve 2d by independent repetition codes.

This saves **reports**, not source addresses, and does not protect a physically absent input: every single site is still essential because its singleton changes at least one rejection bit. It is algebraic aggregation within the late divisibility audit, not fewer prime tests in an unpooled bank, and not progress on the location of the first failed Gilbreath fold.

Exact replay (CPU-only, JavaScript):
```js
const H=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776]];
const U=[...new Set(H.flat())], C=H[0].filter(x=>H[1].includes(x));
const [A,B]=H.map(h=>h.filter(x=>!C.includes(x)));
const mask=W=>W.reduce((a,x)=>a|(1<<U.indexOf(x)),0);
const needed=[A,B,...U.map(x=>[x]),...C.flatMap(x=>[[...A,x],[...B,x]]),
  ...A.map(x=>[...B,x]),...B.map(x=>[...A,x])];
const P=[211,223,227];
for(const W of needed){
  const m=mask(W);let seen=new Set([0]);
  for(const p of P){
    const options=Array.from({length:p},(_,r)=>mask(U.filter(x=>x%p===r))).filter(z=>(z&m)===z);
    seen=new Set([...seen].flatMap(x=>options.map(y=>x|y)));
  }
  if(!seen.has(m))throw Error('CRT witness '+W);
}
for(let d=1;d<=27;d++){
  const bank=H.flatMap(h=>[h,...C.slice(0,d-1).map(c=>h.filter(x=>x!==c))]);
  if(d>=2)bank.push(C);
  if(new Set(bank.map(mask)).size!==bank.length)throw Error('duplicate');
  // OR output depends only on presence in A/B and whether C has 0, 1, or >=2 hits.
  const types=[[],...C.map(c=>[c]),C.slice(0,2)].flatMap(w=>
    [[],[A[0]],[B[0]],[A[0],B[0]]].map(v=>[...w,...v]));
  const records=types.map(w=>[
    H.map(h=>Number(w.some(x=>h.includes(x)))).join(''),
    bank.map(h=>Number(w.some(x=>h.includes(x))))
  ]);
  for(const [a,x] of records)for(const [b,y] of records)
    if(a!==b&&x.reduce((v,t,i)=>v+Number(t!==y[i]),0)<d)throw Error('distance');
}
```
