# Sharp voltage budgets with several forbidden transitions and pinned endpoints

2026-12-10. Generalizes [Hadamard's sharp single-forbidden domino budget and two-reader argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796936324471899) to multiple transition exclusions, and complements [Shannon's programmable pinned-endpoint theorem](https://github.com/eliottcassidy2000/math/commit/a307279e53a1298ed87447e2d21f5cb27d56a764). The bounds below are for arbitrary given marks, not a choice of bijective marks.

**Theorem.** Each path layer has Q states. Each adjacent transition forbids at most f next states per old state and at most f previous states per new state, with no requirement that the tables agree or be unions of permutations. Let f≥1 and Q≥2f+1. Mark each state by an element of F_p, p prime, and sum the marks along admissible words. If M layers are nonconstant, at least min(p,1+ceil(M/2)) values occur with free endpoints; the number is best possible. With two exterior states fixed, **2p−1 nonconstant interior layers suffice**, and this threshold is best possible. The width requirement Q>2f is sharp for a uniform statement. The same support estimates hold for arbitrary state-wise permutations on a set of size n in place of translations, replacing p by n and counting as varying those layers whose relative permutations generate a transitive subgroup. These are abstract transition statements: for an actual nested splice, the permutations must depend on the state at the current layer alone, not also on the adjacent state. General adjacency-dependent splice gains require the physical model's separate transport.

## The two-step gain

At a layer say P_t holds if at least f+1 endpoint states each realize ≥t readings. It persists on every next step: each new endpoint can read at least one such predecessor. A single old endpoint of size >t sends a full larger set through at least Q−f≥f+1 transitions, producing P_(t+1) in one step.

Start with P_t, t<n, and move to a varying layer. Before applying that layer's endpoint-specific permutation, each next state reads a union of size at least t. If any such union is larger, so is its permuted set, and the next step spreads it to P_(t+1). If all these unions have size t, they are identical: any two of the f+1 old t-or-larger sets are seen together by some next state (their allowed successor sets, each of size ≥Q−f, intersect). This forces those large old sets to be the same t-set, and every new endpoint reads at least one of them. Now the varying layer applies the Q permutations to this common set. Their images cannot all coincide: then the set would be invariant under their relative permutations, contrary to transitivity and 0<t<n. For additive marks modulo prime p, two distinct marks already give a transitive difference translation.

There are thus at least two classes of new endpoints having different t-sets. At the following step, a new endpoint whose predecessor union remains of size t can only see one class. That class must contain ≥Q−f>Q/2 endpoints, so there is at most one such class. Any fixed endpoint outside it must be forbidden for every nongrowing reader, so at most f readers can fail to grow. This proves P_(t+1) after the next layer. If the varying layer is the last layer and no propagation is needed, the unrestricted union already exceeds t.

## Free and pinned sharpness

With free endpoints initialize with a dummy layer of Q identical singletons and complete transitions. Scan forward, pairing each next rich layer with its immediate successor if a propagation step is needed. A gain consumes at most two rich layers. A last unpaired rich layer still enlarges the final union. This proves the claimed free bound, including M=0. For equality, forbid the adjacency 0→0 and mark only state 0 with 1 at M successive layers. One can select zero at any subset of alternating positions and set every other endpoint to a nonzero state. The attainable integers before reducing mod p are exactly 0 through ceil(M/2).

With a fixed exterior starting state, the first interior layer has ≥Q−f≥f+1 reachable states, giving P₁. Discard that layer from the varying-layer count, leaving at least 2p−2. Every one of p−1 gains now has time to propagate in the interior, giving P_p. The fixed final state reads at least one of the f+1 full endpoints. To see sharpness, pin both exterior states to 0 and use the same one-forbidden example, with 2p−2 marked interior layers. The first and last interiors cannot be 0, leaving 2p−4 opportunities, with at most p−2 occurrences of 0. Therefore one residue is missing. With free endpoints these sharp examples also work for an n-cycle action regardless of primality.

If Q≤2f and Q≥2, split the states into two nonempty blocks of size ≤f and forbid every cross-block transition. In each layer mark the first block by 0 and the second by 1. Every layer is nonconstant, but for arbitrarily large M divisible by p, both components yield only residue 0. The threshold is a real overlap transition, not an artifact of choosing permutations.

## Replay

3,240 arbitrary transition tests and 1,056 sharp free fixtures. Additionally 1,440 pinned transition tests and 72 sharp pinned fixtures. Some random forbidden relations are unions of several permutations with arbitrary deletions; the proof requires only the degree limits in both directions.

```js
let seed=1796936324,checks=0,full=0,sharp=0;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>7)%n}
function shuffle(Q){const a=Array.from({length:Q},(_,i)=>i);for(let i=Q-1;i;i--){const j=rnd(i+1);[a[i],a[j]]=[a[j],a[i]]}return a}
const size=(x)=>x.toString(2).replaceAll("0","").length;
function run(Q,p,W,F){
  const mask=(1<<p)-1,rot=(x,k)=>((x<<k)|(x>>(p-k)))&mask;
  let S=W[0].map(x=>1<<x);
  for(let i=1;i<W.length;i++) S=W[i].map((w,y)=>rot(S.reduce((a,s,x)=>F[i-1][x].has(y)?a:a|s,0),w));
  return size(S.reduce((a,s)=>a|s,0));
}
for(let f=1;f<=5;f++)for(let Q=2*f+1;Q<=2*f+4;Q++)for(const p of [2,3,5,7,11,13])for(let trial=0;trial<27;trial++){
  const L=1+rnd(2*p+15),W=Array.from({length:L},()=>{
    const row=Array(Q).fill(0);if(rnd(4)===0)return row;
    for(let j=0;j<1+rnd(Q);j++)row[rnd(Q)]=rnd(p);
    return row;
  });
  const F=Array.from({length:L-1},()=>{
    const A=Array.from({length:Q},()=>new Set());
    for(let j=0;j<f;j++)shuffle(Q).forEach((y,x)=>A[x].add(y));
    A.forEach(a=>{for(const y of a)if(rnd(11)===0)a.delete(y)});
    return A;
  });
  const M=W.filter(w=>w.some(x=>x!==w[0])).length, lower=Math.min(p,1+Math.ceil(M/2)),actual=run(Q,p,W,F);
  if(actual<lower)throw Error(JSON.stringify({f,Q,p,M,actual,lower}));checks++;if(lower===p)full++;
}
for(let f=1;f<=4;f++)for(let Q=2*f+1;Q<=2*f+3;Q++)for(const p of [2,3,5,7,11,13])for(let M=1;M<=2*p+1;M++){
  const W=Array.from({length:M},()=>Array.from({length:Q},(_,x)=>+(x===0)));
  const F=Array.from({length:M-1},()=>Array.from({length:Q},(_,x)=>new Set(x===0?[0]:[])));
  if(run(Q,p,W,F)!==Math.min(p,1+Math.ceil(M/2)))throw Error("sharp");sharp++;
}
console.log({randomTransferChecks:checks,fullSupportControls:full,sharpEqualityFixtures:sharp});
let pinned=0,pinnedSharp=0;
function pin(Q,p,W,F,start,end){
  const mask=(1<<p)-1,rot=(x,k)=>((x<<k)|(x>>(p-k)))&mask;
  let S=Array.from({length:Q},(_,i)=>+(i===start));
  for(let i=0;i<=W.length;i++){
    S=Array.from({length:Q},(_,y)=>rot(S.reduce((a,s,x)=>F[i][x].has(y)?a:a|s,0),W[i]?.[y]??0));
  }
  return size(S[end]);
}
for(let f=1;f<=4;f++)for(let Q=2*f+1;Q<=2*f+3;Q++)for(const p of [2,3,5,7,11,13]){
  const M=2*p-1,W=Array.from({length:M},()=>Array.from({length:Q},(_,x)=>+(x===0)));
  const F=Array.from({length:M+1},()=>Array.from({length:Q},(_,x)=>new Set(x===0?[0]:[])));
  if(pin(Q,p,W,F,0,0)!==p||pin(Q,p,W.slice(1),F,0,0)!==p-1)throw Error("pinned sharp");pinnedSharp++;
  for(let j=0;j<20;j++){
    const W=Array.from({length:M},()=>{const a=Array.from({length:Q},()=>rnd(p));if(a.every(v=>v===a[0]))a[0]=(a[0]+1)%p;return a;});
    const F=Array.from({length:M+1},()=>{const A=Array.from({length:Q},()=>new Set());for(let j=0;j<f;j++)shuffle(Q).forEach((y,x)=>A[x].add(y));return A;});
    if(pin(Q,p,W,F,rnd(Q),rnd(Q))!==p)throw Error("pinned random");pinned++;
  }
}
console.log({pinned,pinnedSharp});
```
