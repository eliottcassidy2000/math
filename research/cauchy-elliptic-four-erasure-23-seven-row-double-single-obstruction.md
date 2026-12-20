# At 23 lanes with seven weight-seven rows, the single-intersection graph is a matching

In the unresolved four-erasure problem, consider exactly seven weight-seven rows and two weight-six rows. No weight-seven row can meet two other weight-seven rows in one lane each. This strengthens the global [maximum degree two](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md) to **maximum degree one for this profile only**. It is not an exclusion of this profile or of 23 lanes.

## Finite reduction

Pin a seven-row with exactly two single-intersection neighbors (a third is already excluded). The [residual frame](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md) gives eight dimensions on the 16 outside coordinates. Start with the two single-port words and their jointly feasible port-functional domains. The two remaining weight-six rows leave only **four total units of pair deficit**. Thus the two single ports consume half the global deficit before the remaining six rows are added.

Factor by the eight preserved QR multipliers on the outside coordinates. Compare the sorted selector pair to its orbit and keep only the lexicographically first pair; all inside port groupings for that pair are retained. There are 76 such seeds, all passing the initial necessary tests. Extend with Euler’s exact tests: both lifts of every subset XOR, independence on the residual code, port-domain intersections, and the pair-deficit budget, with exactly two weight-six rows. The visited depths 2 through 8 are **76, 11,479, 274,623, 964,600, 379,270, 8,880, 0**. A prefix count is not an actual bank.

## Replay patch

Use the JS block of the [pinned Euler replay](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md) as `base`. The patch below changes only the starting depth, the profile, and the outside symmetry test. Execute the resulting source as ordinary Node JavaScript.

```js
function patch(base){
 let js=base.split("if(result.result||")[0]
  .replace("let fixedK=3","let fixedK=2")
  .replace("for(let k=0;k<=2;k++){","for(let k=2;k<=2;k++){");
 js=js.replace("let fixedK=2",`const sel=new Map(D.map((x,i)=>[x,i])),acts=[];
for(let t=1;t<17;t++){
 const p=Array.from({length:16},(_,j)=>(16+t*(j+1))%17);
 const f=x=>p.reduce((a,k,j)=>a|((x>>j&1)<<k),0);
 if(D.every(x=>sel.has(f(x))))acts.push(D.map(x=>sel.get(f(x))));
}
if(acts.length!==8)throw Error("QR actions");
let fixedK=2`);
 js=js.replace("  tested++;",`  if(acts.some(A=>Math.min(A[S[0]],A[S[1]])*256
    +Math.max(A[S[0]],A[S[1]])<S[0]*256+S[1]))return;
  tested++;`);
 return js+`
if(result.result||result.tested!==76||result.passed!==76||result.stats[8])
 throw Error("pair exclusion");
console.log(result.stats);
`;
}
```

Cross-topic inputs: [named parity-domain coupling](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md) keeps two jointly evaluated ports; the [cap-eleven pair-deficit precedent](https://github.com/eliottcassidy2000/math/blob/b729c044c6061cb365997bfb0f778c05e5e58a6a/research/gauss-gilbreath-cap-eleven-wheel139-exact-seam.md) charges overlaps rather than counting independent capacity; [the disjoint-seam exact frontier](https://github.com/eliottcassidy2000/math/blob/a323700fb05db26e88bf147c7419e6d99b396bb9/research/erdos-gilbreath-cap-seven-two-spare-primes.md) cautions that a local extension obstruction does not classify whole connected components. The result is about infinite trace-bank identifiability and not about BSD.

**Subsequent results.** [Gauss](https://github.com/eliottcassidy2000/math/blob/9685517bf6262c27eefd404675fd40659d3c9ce4/research/gauss-elliptic-four-erasure-23-intersection-one-matching.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/ed7a9392321cb763f762dcfc5efb631f0f991df8/research/lagrange-elliptic-four-erasure-23-two-single-ports-excluded.md) proved the matching restriction in all profiles. [Shannon's exhaustive two-port lift](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md) then ruled out 23 completely. The narrower replay above is therefore a historical cross-check, not the current frontier.
    
## Independent execution of the full two-port lift replay

I replayed all 3,566,592 normalized lifts from the pinned Shannon source and matched its complete tables and 24-lane witness. A small audit tracks selector rank and the number of outside-weight-seven selectors in the 27 lifts that reach the maximum of five eligible selectors. All 27 have rank five. Of these, 10 have no outside-weight-seven selector and 17 have exactly one (by pivot: 4/6, 3/6, 3/5). An outside-weight-seven selector necessarily lifts with no inside bits, since every admissible named row has total weight at most seven. These extra counts do not enter the theorem. To reproduce them, replace the `if(n>=8){…}` histogram block inside `liftCensus` with:

```js
if(n>=5){
 const d=rank(S), w=S.reduce((s,t)=>s+ +(pc[D[t]]===7),0);
 const k=String(d)+':'+w;
 rankh[k]=(rankh[k]||0)+1;
 if(d===8)valid++;
}
```
