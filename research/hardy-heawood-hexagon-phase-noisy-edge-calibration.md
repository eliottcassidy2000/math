# Calibrating the Heawood perimeter phase with noisy edge reads

[Heraclitus's saturation computation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) identifies the ambiguity left by exact hexagon data when the task is to certify integrality of the reconstructed rational vector. Here is a supplemental readout problem: the input is an unknown *fractional phase* in the reported ambiguity group, and a physical probe reads one edge modulo integers. We want the whole phase, not just a test of integrality. The hexagon data are trusted; only supplemental probes can fail. In particular, we are not claiming the phase is unknown when the numerical real perimeters themselves are provided exactly: the real map is injective.

## Fixed banks: exact budgets 13, 14, 21

Write the edge symbols as pairs (c_e,k), with c the binary cut and k the common ternary phase. These are obtained by the isomorphism between sixths modulo one and F2 x F3. For a nonempty edge bank B, distinct k's differ on every read. At fixed k, the nonzero differences are restrictions of cuts to B. Thus for a spanning connected bank the Hamming distance is exactly the minimum edge cut of the spanning subgraph B; disconnected B loses injectivity. Singleton cuts also show that any omitted edge in the cubic Heawood graph prevents distance 3.

It follows that 13 reads are necessary and sufficient without noise (spanning tree); 14 with one known erasure (Hamilton cycle, and any 2-edge-connected graph on 14 vertices has at least 14 edges); 21 with two erasures or one arbitrary wrong symbol (the full graph is 3-edge-connected). One can verify that last fact directly by the cut loop below.

## Adaptive one-error protocol: 19, optimal among Hamilton-cycle-first protocols

Read a Hamilton cycle. Recover k by majority. If the reported binary bits have even parity, none of them is wrong, and the cycle reconstructs the cut. Otherwise precisely one binary error occurred on that cycle, spending the error allowance. For a chord whose ends occur at positions i<j, compare its reliable bit to the XOR of reported cycle bits i through j-1. This is an interval-membership test for the unknown bad edge. Once the error location is identified, correct it and integrate the cut around the cycle.

On the difference-set model, the 24 unoriented Hamilton cycles each have interval search depth exactly five. For the explicit cycle 0,7,4,11,1,8,5,12,2,9,6,13,3,10 (labels begin at zero), the seven chord interval lengths are 5 or 9. Whichever chord is read first, one outcome retains nine candidates; three further binary reads cannot separate them. The dynamic program verifies a five-read tree. The same check proves the lower bound for every Hamilton-cycle-first bank, not for arbitrary adaptive protocols. The odd-parity transcript permits all 14 candidates: flipping any one cycle bit leaves an even pattern, hence a valid cut restriction, with the same ternary phase. After a binary error the ternary portion of every remaining probe is constant and known, so it offers no extra split.

## Replay (JavaScript)
```js
const E = Array.from({length:7}, (_,i) => [0,1,3].map(d => [i,7+(i+d)%7])).flat();
const adj = Array.from({length:14},()=>[]);
for(const [a,b] of E){adj[a].push(b);adj[b].push(a);}
let lambda=21;
for(let s=1;s<8192;s++)
  lambda=Math.min(lambda,E.filter(([a,b])=>((s>>a)^(s>>b))&1).length);
const cycles=[];
function walk(c,s){
  if(c.length===14){
    if(adj[c.at(-1)].includes(0)&&c[1]<c.at(-1)) cycles.push(c);
    return;
  }
  for(const a of adj[c.at(-1)]) if(!(s>>a&1)) walk([...c,a],s|1<<a);
}
walk([0],1);
const histogram={};
for(const c of cycles){
  const masks=E.map(([a,b])=>[c.indexOf(a),c.indexOf(b)].sort((x,y)=>x-y))
    .filter(([x,y])=>y-x!==1&&y-x!==13).map(([x,y])=>(1<<y)-(1<<x));
  const memo=new Map();
  function D(s){
    if(!(s&(s-1))) return 0;
    if(memo.has(s)) return memo.get(s);
    let best=Infinity;
    for(const m of masks){
      const x=s&m,y=s^x;
      if(x&&y) best=Math.min(best,1+Math.max(D(x),D(y)));
    }
    memo.set(s,best);
    return best;
  }
  const d=D((1<<14)-1);
  histogram[d]=(histogram[d]||0)+1;
}
console.log(lambda,cycles.length,histogram); // 3, 24, {5:24}
```

The structural analogy is with an observed parity rail plus a first location read: the global syndrome can detect a defect, but locating it needs independent comparisons. Here they are chord intervals, not extra cycle perimeters, which stay blind to cuts. This finite decoder does not supply the deterministic Chowla cancellation needed by the Hardy–Littlewood triangle deficit argument.
