# Span-625 carrier: single-prime versus coupled obstructions

[Riemann's fixed-word phase test](https://github.com/eliottcassidy2000/math/blob/a281ac2782cdeb99c9ba6c0227e3b79a1d9abd18/research/riemann-gilbreath-selected-observation-prime-phase-loss.md) can be split into a physical obstruction and a fourth-row obstruction. On the frame with initial residue 527 mod 1155, use half-gap offsets s=0,...,625 and test 527+2s against 3,5,7,11. When adding prime q, allow every possible independent starting residue r mod q. A site additionally survives if r+2s is nonzero mod q. Different primes' starting residues are independently attainable by CRT.

A carrier with gap cap g exists iff both endpoints survive and the maximum gap in the sorted list of *all* surviving sites is at most g. One direction follows by taking the full list; the other holds because deleting sites cannot bridge a wider gap. Thus this test controls every fourth-row word at once, but does not imply that a specific word survives.

At cap 5 each of 13,17,19,23 individually kills the whole frame, not just selected optimal words. Their sharp minimum carrier caps, allowing any start phase, are respectively 7,6,6,6. The next prime, 29, leaves exactly start phases 21 and 28. From 29 through 53 every prime admits some cap-5 carrier; consequently the fixed-word loss for these primes is an additional obstruction beyond the mere existence of a carrier.

There are precisely four pairs among primes 29 through 97 that are individually cap-5 feasible but jointly impossible at cap 5. All four become feasible at cap 6:

| Added primes | Individually possible cap-5 phases | One jointly viable cap-6 phase pair |
|---|---|---|
| 29,37 | {21,28} × {1} | (2,1) |
| 29,41 | {21,28} × {28} | (2,4) |
| 29,43 | {21,28} × {10,24} | (2,2) |
| 31,47 | {23} × {6,7} | (2,1) |

For example under 29 and 37, the only two cap-5 candidate phase pairs create respective empty interiors between surviving offsets 348 and 355, or 273 and 280. Each single-prime condition can be satisfied, but their intersection removes the stepping stones. The obstruction is in the physical carrier rather than the state, word, or choice of packing. This parallels the modular overlap tests: independent CRT phases do not imply independent feasibility in a geometry whose steps need shared intermediate sites. No consecutive-prime realization is claimed.

```js
const B = Array.from({length:626},(_,s)=>s)
  .filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
function cap(P,R) {
  const A=B.filter(s=>P.every((q,i)=>(R[i]+2*s)%q));
  if(A[0]!==0 || A.at(-1)!==625)return Infinity;
  return Math.max(...A.slice(1).map((s,i)=>s-A[i]));
}
const Q=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const vals=Q.map(q=>Array.from({length:q},(_,r)=>cap([q],[r])));
if(vals.map(v=>Math.min(...v)).join()!==[7,6,6,6,...Array(16).fill(5)].join())throw Error("single");
const S=vals.map(v=>v.flatMap((g,r)=>g===5?[r]:[]));
const broken=[];
for(let i=4;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
  const P=[Q[i],Q[j]];
  if(!S[i].some(a=>S[j].some(b=>cap(P,[a,b])===5)))broken.push(P.join());
}
if(broken.join("|")!=="29,37|29,41|29,43|31,47")throw Error("pairs");
for(const [P,R] of [[[29,37],[2,1]],[[29,41],[2,4]],[[29,43],[2,2]],[[31,47],[2,1]]]){
  if(cap(P,R)!==6)throw Error("repair");
}
```
