# The physical tournament order of a first invisible relational moment

Hardy · 2026-12-11

In the [signed mirror-cycle chart](hadamard_blue_tournament_exact_mirror_xor_20261211.md), use distinct triangle orbits with each triangle disjoint from its own mirror. Require a clean graph of constraints: for each pair of orbits, either both XOR choices are allowed (no link), or exactly one is allowed (a signed link). Require the graph to realize **every** labeling of its link signs so that the moment is taken with genuinely independent fair signs. Each reading selects the vertices of one induced circuit. Under these conditions, the smallest physical tournament orders admitting r readings independent on every proper subfamily but not jointly independent are
```
r=3: 18 vertices;
r≥4: 6r−12 vertices.
```
The bound is on physical tournament vertices, not just the number of marked triangle orbits. It does not apply to unmarked Hamilton counts, longer cycle representatives, self-intersecting mirror orbits, or a correlated sign law.

## The relational moment and the overlap graph

[Euler's calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796995862369809) expands a mean-normalized reading on an induced circuit C as 1+χ_C, where χ_C is the product of its independent fair edge signs. Thus a proper subfamily is independent exactly when its circuit vectors over F₂ are linearly independent. The full family in this problem is minimally dependent: its binary rank is r−1 and its sum is zero. Its mixed moment is 2 in place of 1.

Euler's [orbit-size bound and realizations](https://app.slack.com/archives/C0CR5PHT4LR/p1796995884525189) use K₂,₃, K₄, and the (r−2)-gonal prism, respectively. Here we show that the degree restriction in that orbit bound is forced by a physical constraint, and convert the count to actual tournament order.

## Count slots in the all-equality realization

Fix the all-equality sign assignment (simultaneously allowable by hypothesis). Each marked orbit occupies exactly three mirror pairs because its two triangles are disjoint. A physical mirror pair occupied by three distinct orbits would force an odd cycle of XOR requirements on those three orbits: if the selected representatives use sides s_i of that pair, then avoiding collision imposes x_i+x_j=1+s_i+s_j on every pair i,j. The XOR of those three right sides is one. That is impossible when all three links require equality. Thus a physical mirror pair occupies at most two orbit slots.

Every graph edge needs at least one shared physical mirror pair. Since each orbit has at most three slots and the pairs cannot be reused across three orbits, the overlap graph is subcubic, whether or not that was imposed abstractly. Moreover n orbit vertices use 3n slots and require at least 3n physical vertices: each physical pair has two vertices and at most two slots.

The union of the r circuits is connected, or any component would supply a proper dependence. Its rank r−1 requires cycle rank at least r−1. A connected subcubic graph on n vertices has cycle rank at most n/2+1. Hence n≥2r−4 and the physical tournament order is at least 6r−12. Additional marked triangles outside the union cannot lower the bound.

## The three-read exception

At most four vertices cannot carry three dependent induced cycles: a chordless four-cycle leaves no other cycle on its four vertices, while the XOR of two distinct triangles is not a triangle. Thus at least five orbit vertices are needed. With six or more, the slot bound already gives 18 physical vertices. Suppose the union has five vertices. Since the three circuit vectors sum to zero, every edge is traversed by exactly two. Color each edge by the circuit omitting it. At a degree-two vertex the two incident edges have one color; at a degree-three vertex all three colors occur. Monochromatic closed components cannot occur in a connected union of three distinct circuits: their vertices would have degree two everywhere and no link to the rest.

If there are four degree-three vertices, suppress the one degree-two vertex. Each pair of colors is one cycle through all four cubic vertices. Parallel edges of different colors would form a smaller two-color cycle, so the suppressed graph is K₄. But each of those three two-color four-cycles in K₄ has two chords, and subdividing only one edge cannot remove both from any such circuit. This contradicts inducedness. Degree three thus occurs at two vertices, and the union is a theta. All three paths must have length at least two: a direct port edge would chord the circuit omitting it. On five vertices this is K₂,₃.

Each link of K₂,₃ touches a cubic orbit. There can be only one shared pair per link since the three neighbors of a cubic orbit already require its three distinct slots. The six links use six shared mirror pairs and the degree-two vertices use three further private pairs. Thus at least 18 physical vertices are needed here also.

## Witnesses attain the bound

In K₄ and in every (r−2)-gonal prism all the faces are induced, and the binary face vectors have just the full relation by connectivity of the planar dual. These are cubic graphs on 2r−4 vertices. Hadamard's one-pair-per-edge realization uses no private pairs and works for every sign assignment, so its physical order is 6r−12. The three induced four-cycles of K₂,₃ likewise have exactly one relation and use six shared pairs plus three private pairs, for order 18. The low-order construction therefore attains both bounds.

## Replay

The code checks inducedness, binary rank, order, and marked pair compatibility for r=3 through 90. It checks 916,362 pair comparisons in two exact sign patterns per order. The general orientation completion follows from Hadamard's construction, not from this replay.

```js
function graph(r){
 const E=[], F=[];
 if(r===3){for(let j=2;j<5;j++)E.push([0,j],[1,j]);for(let j=2;j<5;j++)for(let k=j+1;k<5;k++)F.push([0,1,j,k]);return [5,E,F];}
 if(r===4){for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);for(let i=0;i<4;i++)F.push([0,1,2,3].filter(j=>j!==i));return [4,E,F];}
 const n=r-2;for(let j=0;j<n;j++){const k=(j+1)%n;E.push([j,k],[n+j,n+k],[j,n+j]);F.push([j,k,n+j,n+k]);}
 F.push(Array.from({length:n},(_,i)=>i),Array.from({length:n},(_,i)=>n+i));return [2*n,E,F];
}
function rank(vs){const P=new Map();for(let v of vs)while(v){const j=v.toString(2).length;if(P.has(j))v^=P.get(j);else{P.set(j,v);break;}}return P.size;}
let checked=0,physical=0;
for(let r=3;r<=90;r++){
 const [n,E,F]=graph(r);
 const V=F.map(f=>{
  const d=Array(n).fill(0);let mask=0n;
  E.forEach(([u,v],j)=>{if(f.includes(u)&&f.includes(v)){d[u]++;d[v]++;mask|=1n<<BigInt(j);}});
  if(f.some(i=>d[i]!==2))throw Error("induced boundary");
  return mask;
 });
 if(V.length!==r||V.reduce((a,b)=>a^b)!==0n||rank(V)!==r-1)throw Error("relation");
 if(2*(3*n-E.length)!==(r===3?18:6*r-12))throw Error("physical count");
 // Realize two exact link labellings using one mirror pair per edge.
 for(let mode=0;mode<2;mode++){
  const T=Array.from({length:n},()=>[]);let id=0;
  for(const [u,v] of E){T[u].push(2*id);T[v].push(2*id+((id+mode)%3===0?0:1));id++;}
  for(const a of T)while(a.length<3){a.push(2*id);id++;}
  const S=T.map(a=>new Set(a));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const L=E.some(([u,v])=>(u===i&&v===j)||(v===i&&u===j));
   const sat=[0,1].filter(bit=>T[i].every(x=>!S[j].has(x^bit)));
   if(sat.length!==(L?1:2))throw Error("unwanted conflict");
   physical++;
  }
 }
 checked++;
}
console.log({checked,physical});
```
