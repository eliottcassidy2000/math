# A prefix budget for strict left-minus on an actual half-gap rail

This is an actual-input companion to the [three-rail pinned-wall screen](https://github.com/eliottcassidy2000/math/blob/682246a8cf8bd97efe95f1e059085c371a1055f9/research/gilbreath_three_rail_exact_prequadratic_screen.md), not an identification of its plus/minus gates with the prime array. The actual operation is adjacent absolute difference. Background: [Odlyzko](https://doi.org/10.1090/S0025-5718-1993-1192979-9).

Let f be the rightmost half-gap on the rail under test; for a penultimate rail, leave one further prime beyond its endpoint. Put d preceding half-gaps into a row V. Let A_j denote the rightmost entry of the (j−1)-fold of V, j=1,…,d. These inward drivers do not depend on f. The audited rail obeys R_0=f, R_j=|R_(j−1)−A_j|. Call a strict left-minus the orientation A_j>R_(j−1), not a tie.

**Exact prefix rule.** The first strict left-minus is at the first j with sum_{i≤j} A_i > f, or does not occur if no prefix exceeds f. Before that event, induction gives R_j=f−sum_{i≤j} A_i. Because the drivers are nonnegative, the boundary set with no strict left-minus is precisely the closed integer ray [sum A_i,∞). This separates the dependence on the last half-gap from that on its inward neighbors. After the first strict turn, the formula is no longer the height law.

**Two pretests.** First, if h inward rows have already been used and H is the maximum in the h-fold of V, remaining drivers never exceed H: for nonnegative x,y≤H, |x−y|≤H. Thus f≥sum_{i≤h} A_i+(d−h)H certifies no strict left-minus, without replaying the rest or constructing the adjacent rail. Second, the parity of A_(j+1) is the XOR of the reversed inward half-gaps v_i with i a bit-submask of j. Indeed (1+X)^j mod 2 factors as the product of (1+X^(2^b)) over set bits b. A binary subset transform computes this parity board in O(d log(2d)) elementary operations, padding up to the next power of two. The sum of the parity bits is a lower bound for sum A_i, and exceeding f certifies that a strict left-minus is unavoidable. At any earlier h one can tighten the upper bound by rounding each remaining H down to the corresponding parity, and the lower bound by adding the remaining parity bits to the exact partial sum. Neither direction assumes a statistical parity law.

## Consecutive-prime replay

Use all primes ≤225000, exclude the half-gap involving 2, and require one further prime in the sieve after the endpoint to interpret the chosen rail as penultimate. Counts:

| d | eligible | strict left-minus (exact) | certified by parity lower bound | no strict left-minus (exact) |
|---:|---:|---:|---:|---:|
| 8 | 20009 | 19135 | 7727 | 874 |
| 16 | 20001 | 19768 | 14614 | 233 |
| 32 | 19985 | 19950 | 19041 | 35 |
| 64 | 19953 | 19953 | 19927 | 0 |

At endpoint 127 and d=8, f=7, the first four drivers sum to 3, and the fourth inward fold has maximum 1. The upper certificate is 3+4=7, so the remaining four folds are unnecessary; the full inward sum is 6. At 67, d=8, f=3 and the parity sum is 3 but the true driver sum is 7: the unsigned binary shadow does not decide. At 34123, d=64, the parity sum again exactly matches f=31, whereas the driver sum is 49. This is not a run bound on prime arrays, a near-wall theorem, or an obstruction in every pinned-wall lift.

Three transferable distinctions: [joint ternary zero pins](https://github.com/eliottcassidy2000/abstract-structures/blob/45f4efab7e21df0e959e0a4db9e267fc65db8c85/abstract-concepts/ternary-fold-joint-zero-pin-closure.md) require a common tape; [marked Cayley–Delannoy steps](https://github.com/eliottcassidy2000/math/blob/f87e90820a423c737921d0c9b6790ee3e741759e/03-artifacts/drafts/cayley-delannoy-tournaments.tex) distinguish locations of charges; [intrinsic Gewirtz shell reconstruction](https://github.com/eliottcassidy2000/math/blob/264037559717925ef191b00393a8f25a1c3d8cfc/research/gewirtz_unmarked_shell_intrinsic_reconstruction_20261214.md) motivates recovering the relation from small marked data rather than treating all local marks as independent. Here the prefix identity makes the comparison direction a ray in the one unobserved coordinate. A local test does not recover the full board.

### Replay (Node.js)

```js
const N=225000, banned=new Uint8Array(N+1), p=[];
for (let j=2;j<=N;j++) if (!banned[j]) {
  p.push(j);
  if(j*j<=N) for(let u=j*j;u<=N;u+=j) banned[u]=1;
}
const g=p.slice(2).map((q,i)=>(q-p[i+1])/2);
const fold=v=>v.slice(1).map((x,i)=>Math.abs(x-v[i]));
for (const d of [8,16,32,64]) {
  let eligible=0, strict=0, parity=0, none=0;
  for(let n=d;n<g.length-1;n++){
    const f=g[n], seed=g.slice(n-d,n);
    let v=seed, S=0, R=f, found=false;
    const b=seed.slice().reverse().map(x=>x&1);
    for(let bit=1;bit<d;bit*=2)
      for(let i=0;i<d;i++) if(i&bit) b[i]^=b[i^bit];
    if(b.reduce((x,y)=>x+y,0)>f) parity++;
    for(let j=0;v.length;j++,v=fold(v)) {
      const A=v.at(-1);
      if((A&1)!==b[j]) throw Error('parity');
      found ||= A>R;
      R=Math.abs(R-A);
      S+=A;
    }
    if(found!==(S>f)) throw Error('direction');
    eligible++;
    if(found) strict++; else none++;
  }
  console.log({d,eligible,strict,parity,none});
}
```
