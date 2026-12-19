# Exact parity report and fan-in budgets through distance 24

Extend [Euler's distance-four parity repair](https://github.com/eliottcassidy2000/math/blob/395eafff5b7541c4723a340a70c33954bb7c3932/research/euler-cap-twelve-mixed-noise-conflict-graph.md) for the 32 maximal cap-twelve shapes. Keep the original 165 source reports. An extra parity report is the parity of chosen *true* source coordinates before corruption of that report. It is supplied through a separate channel, not calculated from already-corrupted source reads. Fan-in counts site occurrences per report.

For target distance D with 4≤D≤24, the exact minimum number of extra reports is **D−3**. The exact minimum total fan-in, even allowing more reports, is

    B(D)=2[(D−3)+(D−4)_+ +(D−7)_+ +(D−12)_+].

Both optima are attained together, with maximum fan-in **ceil(B(D)/(D−3))**. For 4≤D≤19 and *any* allowance R≥D−3, the exact minimum maximum fan-in with at most R reports is ceil(B(D)/R).

For example two wrong bits need distance five: use XOR(32,132,6) and XOR(32,132,152), two three-input parities. At distance 24 there are 21 extra reports of fan-in at most seven, enough for eleven wrong bits or any mix of f flips and e marked erasures with 2f+e≤23. The bounds hold with or without an unknown starting phase; we charge different physical parity channels separately, whether or not two implement the same Boolean function.

## Lower bound: eight disjoint supports

The certified shape set has pairs with the following eight mutually disjoint difference supports. Their sizes are 3,3,4,4,7,7,12,12.

    [[30,31,32],[132,133,134],[6,8,11,12],[152,153,156,158],[57,58,60,62,65,95,96],[68,69,99,102,104,106,107],[15,16,17,18,19,20,21,22,23,24,25,26],[138,139,140,141,142,143,144,145,146,147,148,149]]

A pair differing in exactly s ordinary reports requires (D−s)_+ additional odd intersections. Each such intersection costs one or more fan-in incidences in that support. Summing over the eight disjoint sets proves B(D). A size-three pair forces D−3 reports, and averaging over R reports proves the maximum-fan-in bound.

## Upper construction

Give each group its own contiguous allocation of (D−s)_+ slots around an R-slot cycle. Start each allocation where the previous one ended. No group uses a slot twice. Within each occupied group/slot incidence choose exactly one representative. The slot weights differ by at most one.

Through D=19, use the representative vector (32,132,6,152,95,69,15,139) in every occurrence. From the certified short-support list, a pair at distance s<19 either sees one representative from a group of size at most s, or sees two. The two-representative cases are groups of sizes 3 and 12 when the source distance is 15, or 4 and 12 when it is 16. For one representative its assigned number of slots covers the entire deficit. For two, the symmetric difference of allocated slots has size at least the difference in their counts: nine or eight, respectively, whenever those source distances need augmentation. This covers those deficits through 19 with no assumption on overlap.

At D=20,…,24 use the same cycle with R=D−3 and vary the representatives in the two size-seven groups according to the following zero-based strings. Each successive digit indexes one choice in that group's displayed support, in slot-assignment order. The proof does not assume any independence of shape pairs.

    {"20":["5505525535565","1211611111111"],"21":["35025056025023","11652441131016"],"22":["550006552256462","611161621645003"],"23":["5655603040045552","1115221616106446"],"24":["50554545500006556","61664561154101611"]}

The exact checks below verify all 496 same-phase pairs for each of these five certificates. For opposite phases the original source distance is at least 165−93=72, so no mixed-phase pair creates a further requirement.

## Exact replay

Append to the certified wheel replay retaining the final map A.

~~~js
const W=[...A.values()];
const P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((b,j)=>((b^v[j])>>1)&1?[j]:[])));
const G=[[30,31,32],[132,133,134],[6,8,11,12],[152,153,156,158],[57,58,60,62,65,95,96],[68,69,99,102,104,106,107],[15,16,17,18,19,20,21,22,23,24,25,26],[138,139,140,141,142,143,144,145,146,147,148,149]], rep=[32,132,6,152,95,69,15,139];
const ex={"20":["5505525535565","1211611111111"],"21":["35025056025023","11652441131016"],"22":["550006552256462","611161621645003"],"23":["5655603040045552","1115221616106446"],"24":["50554545500006556","61664561154101611"]}, seen=new Set(P.map(s=>s.join()));
if(W.length!==32||new Set(G.flat()).size!==G.flat().length||!G.every(s=>seen.has(s.join()))||Math.max(...P.map(s=>s.length))!==93)
 throw Error("incorrect census");
for(const p of P.filter(s=>s.length<19)){
 const j=rep.flatMap((x,i)=>p.includes(x)?[i]:[]), m=j.map(i=>G[i].length).sort((a,b)=>a-b);
 if(!(j.length===1&&m[0]<=p.length || j.length===2&&
  (p.length===15&&m.join()==="3,12"||p.length===16&&m.join()==="4,12")))
   throw Error("short support classification");
}
for(let d=4;d<=24;d++){
 const r=d-3, B=Array.from({length:r},()=>[]);
 let k=0;
 for(let j=0;j<G.length;j++)for(let z=0;z<Math.max(0,d-G[j].length);z++){
  const x=d>=20&&(j===4||j===5)?G[j][+ex[d][j-4][z]]:rep[j];
  if(x===undefined)throw Error("missing representative");
  B[k++%r].push(x);
 }
 if(Math.max(...B.map(x=>x.length))!==Math.ceil(k/r) ||
    Math.min(...P.map(s=>s.length+B.filter(p=>p.reduce((a,b)=>a^Number(s.includes(b)),0)).length))!==d)
  throw Error("balanced parity certificate");
}
~~~

This result concerns finite source coding on admissible patterns. It is not a bound on the occurrence of longest prime runs or a proof of a Rule 30 prize.
