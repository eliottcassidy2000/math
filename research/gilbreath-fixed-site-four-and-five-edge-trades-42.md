# Frozen guard edges: paired rectangles, octagons, and a sharp five-edge 42-cycle move

Freeze the sites and every prime label, as in [the three-edge theorem](https://github.com/eliottcassidy2000/math/blob/a8d814c8c3963a76fc5a32040e2247cc851b86ac/research/ramanujan-gilbreath-fixed-vertex-rainbow-three-edge-trades.md). A k-trade removes k edges and inserts k different edges with the same length multiset, retaining degree two. This freezes every wheel and the singular series. Connectedness is an additional condition; there is no claim about consecutive primes.

## Classification at four changed edges

The balanced red-blue difference splits into alternating simple circuits, each with at least two edges of each color. Thus there is either an octagon or two rectangles (which need not be vertex-disjoint).

**Paired rectangles.** A single rectangle has disjoint old and new pairs of lengths: each old edge shares a marked endpoint with each new edge. Hence the two rectangles must exchange their entire pairs across one another. Their two length pairs have form m±(a+b)/2 and m±|a−b|/2 with positive shore spacings a,b. Pair exchange requires identical centers m, identical unordered spacings {a,b}, and opposite switches (outer to inner, inner to outer). Conversely this suffices. A sum-of-squares cancellation alone does not enforce both equality conditions.

**Octagon.** Index the old matching (x_i,y_i) and the new matching (x_i,y_(i+1)) modulo four. An inserted length cannot match the old from its row or column. Its only two candidate label indices are i+2 and i+3; this allowed bipartite graph is one even cycle, so a perfect matching takes the same shift at every i. Consequently one of the following full systems is necessary and sufficient:
    
    x_(i+2)−x_i = y_(i+2)−y_(i+1) for every i, or
    x_(i+3)−x_i = y_(i+3)−y_(i+1) for every i.

The first forces equal opposite-pair sums on the upper shore, the second on the lower shore; those alone are only necessary.

## Census on the frozen witnesses

Counts are (all trades, connected trades).

| Pinned placement | Three edges | Four edges | Five edges |
|---|---:|---:|---:|
| [Fermat's 42](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md) |0,0|0,0|1,0|
| [Heraclitus's 42](https://github.com/eliottcassidy2000/math/blob/701aeb1ab326201adc0d2739b3afea64a09660eb/research/heraclitus-gilbreath-full-wheel-rainbow-cycles-through-42.md) |2,0|0,0|3,1|
| [Published 30](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md) |1,1|1,1|0,0|

Thus five is sharp for a connected change of the Heraclitus placement. Its unique connected five-edge move replaces
    
    (30,827), (438,1097), (168,1031), (6,893), (210,803)
    with
    (30,893), (438,1031), (168,827), (6,803), (210,1097).

The moved palette is {593,659,797,863,887}. The two smaller three-edge trades disconnect. One of the other five-edge trades couples a rectangle with a hexagon and also disconnects.

The unique four-edge move for the 30-cycle is the connected octagon
    
    (132,551), (72,575), (198,641), (48,617)
    becomes
    (132,575), (72,641), (198,617), (48,551).

## Replay

Enumerate each set of removed edges. Degree preservation requires that replacements permute their upper ends against their lower ends, including multiplicities. Keep exactly the removed palette, and require that each inserted edge is genuinely new. Deduplicate equal edge sets and then count components. This enumeration does not assume that the removed edges are a matching.

```js
const W={"F42":[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091],"H42":[0,1103,132,851,288,971,30,827,240,1013,366,1043,96,1007,438,1097,36,737,120,977,48,1001,18,845,246,1085,72,725,168,1031,12,821,78,1055,6,893,252,1073,42,803,210,1091],"R30":[0,683,42,551,132,485,126,593,162,653,252,635,78,467,6,623,102,665,12,671,72,575,96,545,198,641,48,617,30,677]};
function run(w,k){
 const E=w.map((x,i)=>x<w[(i+1)%w.length]?[x,w[(i+1)%w.length]]:[w[(i+1)%w.length],x]), U=new Set(E.map(e=>e.join(","))), n=w.length;
 const I=[],out=[];
 function test(){
   const R=I.map(i=>E[i]), A=R.map(e=>e[0]), B=R.map(e=>e[1]), P=R.map(([a,b])=>b-a);
   const opts=A.map(a=>B.map((b,j)=>[j,b-a]).filter(([j,d])=>P.includes(d)&&!U.has(a+","+B[j])));
   const sets=new Set(), J=[],S=[];
   function pm(i,sel){
    if(i===k){
      const K=S.map(e=>e.join(",")).sort().join(";");if(sets.has(K))return;sets.add(K);
      const adj=new Map(w.map(x=>[x,[]]));for(const [a,b] of E.filter((e,t)=>!I.includes(t)).concat(S)){adj.get(a).push(b);adj.get(b).push(a);}
      let comps=0;const seen=new Set();for(const x of w)if(!seen.has(x)){comps++;const Q=[x];seen.add(x);for(let t=0;t<Q.length;t++)for(const z of adj.get(Q[t]))if(!seen.has(z)){seen.add(z);Q.push(z);}}
      out.push({R,S:S.slice(),J:J.slice(),comps});
      return;
    }
    for(const [j,d] of opts[i])if(!(sel>>j&1)&&!S.some(([a,b])=>b-a===d)){S.push([A[i],B[j]]);J.push(j);pm(i+1,sel|1<<j);J.pop();S.pop();}
   }pm(0,0);
 }
 function choose(a){if(I.length===k){test();return;}for(let i=a;i<=n-k+I.length;i++){I.push(i);choose(i+1);I.pop();}}
 choose(0);return out;
}
for(const [name,w] of Object.entries(W)){
 const result=[3,4,5].map(k=>{const t=run(w,k);return [t.length,t.filter(u=>u.comps===1).length];});
 console.log(name,result);
}
```

Mechanisms borrowed separately: [mod-two boundary versus Gram kernel](https://github.com/eliottcassidy2000/math/blob/f76f954e196f6127fbce4ff4cf8180d945b063b6/07-reflections/jc-boundary-relations-are-a-mod-two-presentation-not-a-gram-kernel-20260728.md) distinguishes balanced incidence from matching moments; [moving-site reflection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/effective-count-reflection-balancing-convex-parity-charts.md) motivates retaining center and spacings; [Petersen calibration](https://github.com/eliottcassidy2000/math/commit/11031d95c95e9caeeb3c2359a41b25ef66a298ac) motivates checking the single global cycle separately from each move's local legality.
