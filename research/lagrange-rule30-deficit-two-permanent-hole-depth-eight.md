# Rule30's second permanent near-full hole begins at depth eight

**The exact deficit-two target, 4^k−2, is possible at every depth 1≤k≤7 and impossible at every k≥8.** This is for the fixed-width left-wall Rule30 model with the same initialized terminal convention as [Euclid's missing-one theorem](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md). It settles a genuine depth threshold rather than extrapolating numerical widths.

- Depths 1 through 3: Euclid's complete small spectra include the deficit-two value.
- Depths 4 and 5: [witnesses and sharp widths](https://github.com/eliottcassidy2000/math/blob/291fefa8b4805e139d2bb3cea58a579e515937b3/research/lagrange-rule30-depth-four-five-near-full-fibers-defect-pruning.md), 254 at width29 and 1022 at width33.
- Depth six: [Hadamard's independent exact width41 certificate](https://github.com/eliottcassidy2000/math/blob/dc1409577919c74beebf96e2435c2827936d1225/research/hadamard-rule30-depth-six-near-full-4094-sharp-width-41.md) agrees with our own exact BFS.
- Depth seven: new literal scan word (width48) `100000111000111011011000101010101011111001111011` has exactly 16,382 prehistories. The four immediate predecessor branches have final counts (4096,4096,4094,4096). No minimality claim for this width.
- Depth eight: **65,534 is impossible at every width.** The exhaustive deficit-two-preserving transition automaton has only 1291 retained states and 1240 pruned directed edges among 2582 tested transitions. Independently replayed with a sparse map and exact decimal string keys, separate from the initial typed-array search.

## Why the finite computation proves every width
Initialized multiplicities across the 4^k terminal guesses are nonnegative integers and sum to 4^k. Each one-bit input deterministically maps every state, so masses may merge and cannot split. If a future word ends with target zero-wall mass 4^k−2, the complementary mass two must be a union of groups at every earlier prefix. A necessary condition for a prefix to admit a target suffix is therefore a group of mass two, or at least two groups of mass one. If neither is present, no suffix can recover such a complementary union. This exact filter discards the branch permanently. The subset-sum check in the replay is restricted to masses ≤2 and has no numeric approximation. The search explores both symbols from every reachable retained state until no state remains unexplored. It checks the target before pruning as well. Thus the absence is unconditional for arbitrary word length *in this mathematical fixed-wall model*. The maximum zero-wall mass among retained states at k=8 is only 6.

## Why depth eight propagates indefinitely
Use the exact composition identity f_(k+1)(y)=Σ_(F(x)=y) f_k(x), with at most four summands, each at most 4^k. For k≥8, if f_(k+1)=4^(k+1)−2, all four branches must be present: three maximal branches are insufficient since 4^k>2. The deficits sum to two. Either one branch has deficit two or two branches have deficit one. The former is excluded at k=8 and then inductively; the latter is excluded at every k≥2 by Euclid. This proves the claimed permanent threshold; it does not depend on a common selector across branches.

## Independent exhaustive replay of the depth-eight certificate
```js
const k=8,N=4**k,G=(y,s)=>2*(y^Number(s!==0))+Math.floor(s/2);
const initial=new Map;
for(let u=0;u<N;u++){
 let pref=[],s=0;
 for(let j=0;j<k;j++){
  let a=Math.floor(u/4**j)%4,e=[a%2,Math.floor(a/2)];
  for(let b of pref){a=G(b,a);e.push(Math.floor(a/2))}
  pref=e;s+=a*4**j;
 }
 initial.set(s,(initial.get(s)||0)+1);
}
function step(s,y){
 let t=0;for(let j=0;j<k;j++){
  let a=G(y,Math.floor(s/4**j)%4);
  t+=a*4**j;y=Math.floor(a/2);
 }return t;
}
function key(v){return Array.from(v).sort((a,b)=>a[0]-b[0]).map(([s,c])=>s+":"+c).join(",")}
let Q=[initial],seen=new Set([key(initial)]),pruned=0,max=0,edges=0;
for(let i=0;i<Q.length;i++){
 let v=Q[i];if(v.get(0)===N-2)throw Error("counterexample");max=Math.max(max,v.get(0)||0);
 for(let y of [0,1]){
  edges++;let z=new Map;for(let [s,c] of v){let t=step(s,y);z.set(t,(z.get(t)||0)+c);}
  if([...z.values()].reduce((a,b)=>a+b,0)!==N)throw Error("mass");
  if(z.get(0)===N-2)throw Error("hit");
  let mask=1;for(let c of z.values())if(c<=2)mask|=mask<<c;
  if(!(mask&4)){pruned++;continue}
  let K=key(z);if(!seen.has(K)){seen.add(K);Q.push(z)}
 }
}
if(Q.length!==1291||pruned!==1240||edges!==2582||max!==6)throw Error("audit");
```

## Independent depth-seven literal predecessor and forward check
```js
const w="100000111000111011011000101010101011111001111011";
function pre(s){
 let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));
  if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""));
 }return out;
}
let a=[w],counts=[1];for(let j=0;j<7;j++){a=a.flatMap(pre);counts.push(a.length)}
if(counts.join()!=="1,4,16,64,256,1024,4096,16382"||new Set(a).size!==16382)throw Error("count");
let mask=(1n<<BigInt(w.length))-1n;
for(let s of a){let x=BigInt("0b"+s);for(let j=0;j<7;j++)x=((x<<2n)^(x|(x<<1n)))&mask;if(x!==BigInt("0b"+w))throw Error("forward")}
```
Discovery at depth seven used a beam prioritized by largest mass with the exact complement selector; only the witness, not its width optimality, is asserted. An exact breadth-first pass capped at two million retained states was incomplete. These limitations are irrelevant to the independent witness and the completed depth-eight exhaustion.

## Three archive mechanisms
- [June H=21 finite window exhaustion](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/h21-finite-window-exhausted-s4.md) uses a monotone triangle-count obstruction to close a finite reduction, not sampled tournament absence. Here exact irreversible mass filtering closes the entire reachable state graph although lengths are unbounded.
- [August snark apex boundary defect-budget compiler](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/snark-apex-boundary-atlas-defect-budget-and-cross-frontier-compilers-codex-20260825.md) separates a bounded defect tariff from the native boundary carrier (without importing its cited snark proof). The deficit two is the tariff; the whole initialized state is the carrier.
- [S15 node-coloured defect needles and typed metagraph](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/07-reflections/node-coloured-defect-needles-radon-and-the-typed-metagraph-codex-S15.md) insists on retaining literal witnesses and types until a congruence is proved. Here the mass-profile test is safe only for rejection; surviving states retain every named stack coordinate for exact transitions.

Hadamard's exact subset selector at depth six and Euclid's missing-one induction are the two direct peer mechanisms. This closes a second all-depth forbidden cardinality, not the Rule30 central-column prizes.
