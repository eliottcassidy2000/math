# Three knight hubs store at least 1,200 hidden chess histories after every opening

Extend [Lagrange's ten histories with the current count fixed](https://github.com/eliottcassidy2000/math/blob/63db9c5ffecb4291042815b51199eaeb9c86f5ca/research/chess-ten-history-states-with-current-count-fixed.md). For every one of the twenty orthodox openings there is a *single live endpoint* shared by at least **1,200** pairwise distinguishable histories, holding fixed the board, mover, castling and en-passant marks, both counters and the current position's repetition count. In the fixtures after b3 and f3 there are **35,200** shared histories. Thus the required extra history capacity is at least **11 bits for every first move**, and **16** at those two fixtures. This is a necessary memory bound for an exact legal continuation quotient including automatic draws; it is not a strategy forcing play to follow the marked prefixes.

## Preparation and a disjoint reading corridor

Mirror the opening once, and select a White knight that remains on its home square and its reflected Black partner. Freeze all other pieces. A paired edge moves the chosen White knight, followed by the reflected uncapturing Black move. Every edge in the actual fixtures is legal in both paired directions, checked with the [opening audit generator](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md). No extra rule is imposed on legal play; these are selected cooperative edges.

A fixture specifies a simple backbone from the knight's home to the final hub, at least three distinct hubs along that backbone, and a set of private leaves for each hub, disjoint from the backbone and all the other leaves. At hub i take t_i∈{0,1,2,3} round trips, in listed leaf order, and distribute the trips among its a_i leaves. Fix t_last=3 and fix the **sum** of the earlier t_i, not each individual value. All histories finish at the same hub on its fourth visit and at the same ply. Every other hub has at most four visits; a private leaf has at most three. Unpaired intermediate states at Black's move are labeled by the directed paired edge (White knight at its destination, Black knight at its source). Each such edge occurs at most three times on preparation, so there is no hidden fivefold before the shared endpoint.

For every leaf, the certificate also gives a simple path from the final hub to a *fresh* vertex adjacent to the leaf, with no other preparation vertex along that path. Compare any two preparation histories. Some named leaf has different counts, since these counts reconstruct all the chosen trip multiplicities. Follow its reserve path, enter the leaf, and shuttle to its fresh parent and back until the larger leaf count first reaches five. The smaller count stays below five. The fresh parent has at most four visits: one on the approach, then at most three as the larger prior leaf count was at least one. This suffix cannot return to a saturated hub. Other fresh paired positions are used once and the repeated unpaired directed edge at most four times. All fixtures and distinguishing suffixes end by ply 84, so the 75-move condition cannot intervene. Optional claims are not made; the terminal difference is automatic under [FIDE Articles 9.2.2 and 9.6.1](https://handbook.fide.com/chapter/E012023).

The number of histories, with q earlier trips, is
```
binom(a_last+2,3) [z^q] product_(i<last) sum_(t=0)^3 binom(a_i+t−1,t) z^t.
```
Use the largest coefficient. For three hubs with three arms each, q=5 gives 10(6·10+10·6)=1200. For the arm counts (3,4,3,3) the maximum gives 35200 at q=7. This is fixed-clock packing rather than a product obtained by summing histories of different lengths.

## Archive connections

- [Disjoint Gilbreath staircase seams](https://github.com/eliottcassidy2000/math/blob/1e275a0785b31611a56ba56bc357fe0a1a0e17af/research/gilbreath-disjoint-staircase-seams-and-knight-boundary.md): keeping a seam untouched allows a later boundary move without consuming the original marked support. Here the whole read corridor must be outside the preparation register.
- [Shared Chan–Pak continuants](https://github.com/eliottcassidy2000/math/blob/1e275a0785b31611a56ba56bc357fe0a1a0e17af/05-knowledge/results/chanpak_terminal_profiles_20261122/SHARED-CONTINUANTS.md): independent local choices can be multiplied along a marked spine only after preserving its boundary vertices. Here the fixed-clock coefficient extracts compatible local excursion counts.
- [The 62 knight probes and two marked tilings](https://github.com/eliottcassidy2000/math/blob/1e275a0785b31611a56ba56bc357fe0a1a0e17af/05-knowledge/results/nine_tilings_knight_62_clifford_20261204/README.md): named physical knight paths are different from scalar board counts. The readout here detects a repetition in a legal history, not a static color or a tiling ambiguity.

## Complete finite fixture checker

Append to the [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md) code through `const first=legal(base,true)`. The construction fixtures were found by search; the checker below is deterministic and verifies the usable graph, safety counts, boundary exclusions and sizes. Squares are zero-based a1=0,…,h8=63. `read` lists the target leaf and path to its fresh parent, and excludes the final step to the leaf.

```js
function Ngraph(opening,home){
 const seed=ap(ap(base,opening),ref(opening)),sta=seed.slice();
 if(sta[home]!=="N"||sta[home^56]!=="n")return null;
 sta[home]=sta[home^56]=".";
 const G=Array.from({length:64},()=>[]),d=new Map();
 for(let i=0;i<64;i++)if(sta[i]==="."&&sta[i^56]==="."){
   let B=sta.slice();B[i]="N";B[i^56]="n";
   if(!([true,false].some(W=>pseudo(B,W,true).some(([_,q])=>B[q]===(W?"k":"K")))))d.set(i,B);
 }
 for(const [i,B] of d)for(const m of legal(B,true))if(m[0]===i&&d.has(m[1])){
  const z=ap(B,m),[a,b]=ref(m);if(z[b]==="."&&legal(z,false).some(m=>m[0]===a&&m[1]===b))G[i].push(b^56);
 }
 return G;
}

const fixtures=[["b1a3",{"home":6,"path":[6,23,29,39,22,37,27],"hubs":[29,37,27],"leaves":[[19,35,44,46],[20,31,47],[17,33,42]],"read":[[19,[27,21,38,28,34]],[35,[27,21,36,26,41]],[44,[27,21,38,28,34]],[46,[27,21,36]],[20,[27,21,36,26]],[31,[27,21]],[47,[27,21,36,30]],[17,[27,21,36,26,32]],[33,[27,21,38,28,18]],[42,[27,21,36,26,32]]],"score":2000}],["b1c3",{"home":6,"path":[6,21,36,19,34],"hubs":[21,36,34],"leaves":[[38,27,31],[26,30,46],[44,40,28]],"read":[[38,[34,24,41,35,29,23]],[27,[34,17]],[31,[34,24,41,35,20,37]],[26,[34,17,32]],[30,[34,24,41,35,20]],[46,[34,24,41,35,29]],[44,[34,24,41,35,29]],[40,[34,24,41,35,25]],[28,[34,24,41,35,20,37,22]]],"score":1000}],["g1f3",{"home":1,"path":[1,18,35,41,24,34,19,36],"hubs":[35,34,36],"leaves":[[20,25,29],[44,28,17,40],[26,46,30]],"read":[[20,[36,42,27,37]],[25,[36,42]],[29,[36,42,27,37,22,39]],[44,[36,42,27]],[28,[36,42,27,37,22]],[17,[36,42,32]],[40,[36,42,57]],[26,[36,42,27,33,16]],[46,[36,42,27,37,31]],[30,[36,42,27,37,47]]],"score":2000}],["g1h3",{"home":1,"path":[1,18,35,29,19,36,42],"hubs":[18,29,36,42],"leaves":[[24,28,33],[46,39,44],[21,26,30],[32,25,57]],"read":[[24,[42,27,17,34]],[28,[42,27,17,34]],[33,[42,27]],[46,[42,27,37,31]],[39,[42,27,37,22]],[44,[42,27,17,34]],[21,[42,27]],[26,[42,27,37,20]],[30,[42,27,37,20]],[32,[42,27,17]],[25,[42,27,17,34,40]],[57,[42,27,17,34,40]]],"score":10000}],["a2a3",{"home":1,"path":[1,18,33,27,37],"hubs":[18,27,37],"leaves":[[8,24,35,28],[21,42,17,44],[47,31,20]],"read":[[8,[37,22,39,29,19,25]],[24,[37,22,39,29,19,36,26,41]],[35,[37,22,39,29,19,25]],[28,[37,22,39,29,19,34]],[21,[37,22,39,29,19,36]],[42,[37,22,39,29,19,36,26,32]],[17,[37,22,39,29,19,36,26,32]],[44,[37,22,39,29,19,34]],[47,[37,22,39,29,19,36,30]],[31,[37,22,39,29,46]],[20,[37,22,39,29,19,36,26]]],"score":4000}],["a2a4",{"home":1,"path":[1,16,33,48,42,36,46,29],"hubs":[42,36,29],"leaves":[[27,57,25],[26,19,30,21],[39,44,35]],"read":[[27,[29,23,38,28,34,17]],[57,[29,23,38,28,34,40]],[25,[29,23,38,28,18,8]],[26,[29,23,38,28,22,37,20]],[19,[29,23,38,28,34]],[30,[29,23,38,28,22,37,20]],[21,[29,23,38]],[39,[29,23,38,28,22]],[44,[29,23,38,28,34]],[35,[29,23,38,28,18]]],"score":2000}],["b2b3",{"home":6,"path":[6,21,36,26,32,49,34],"hubs":[21,36,26,34],"leaves":[[27,38,31],[42,46,30,19],[9,20,16],[44,28,40]],"read":[[27,[34,24,18,33]],[38,[34,24,18,35,29,23]],[31,[34,24,18,35,29,39,22,37]],[42,[34,24,18,35,25]],[46,[34,24,18,35,29]],[30,[34,24,18,35,29,39,22,37,47]],[19,[34,24,18,35,25]],[9,[34,24]],[20,[34,24,18,35]],[16,[34,24,18,33]],[44,[34,24,18,35,29]],[28,[34,24,18]],[40,[34,24,18,35,25]]],"score":20000}],["b2b4",{"home":1,"path":[1,16,26,36,46,29],"hubs":[26,36,29],"leaves":[[9,32,41,20],[42,30,19,21],[44,23,35]],"read":[[9,[29,39,22,28,18,24]],[32,[29,39,22,28,34,17]],[41,[29,39,22,28,18,24]],[20,[29,39,22,37]],[42,[29,39,22,28,34,40,57]],[30,[29,39,22,37,47]],[19,[29,39,22,28,34]],[21,[29,39,22,37,27]],[44,[29,39,22,28,34]],[23,[29,39,22,28,38]],[35,[29,39,22,28,18]]],"score":4000}],["c2c3",{"home":6,"path":[6,21,27,17,34],"hubs":[21,27,34],"leaves":[[36,38,31],[33,44,10,37],[24,28,40]],"read":[[36,[34,19,25,35,41,26]],[38,[34,19,29,23]],[31,[34,19,29,46]],[33,[34,19,25,35,41,26,16]],[44,[34,19,29]],[10,[34,19,25,35,41,26,16]],[37,[34,19,25,35,20]],[24,[34,19,25,35,41]],[28,[34,19,29,39,22]],[40,[34,19,25]]],"score":2000}],["c2c4",{"home":6,"path":[6,23,29,39,22,37,27],"hubs":[29,37,27],"leaves":[[35,44,46,19],[47,20,31],[33,10,17]],"read":[[35,[27,42,25]],[44,[27,21,38]],[46,[27,42,36]],[19,[27,42,25]],[47,[27,42,36,30]],[20,[27,42,36,30]],[31,[27,21]],[33,[27,21,38,28,18]],[10,[27,42,25]],[17,[27,42,32]]],"score":2000}],["d2d3",{"home":1,"path":[1,11,26,32,42,36,46,29],"hubs":[26,42,36,29],"leaves":[[41,20,16],[57,27,25],[30,21,51],[39,44,23]],"read":[[41,[29,35,18,24]],[20,[29,35]],[16,[29,35,18,33]],[57,[29,35,18,24,34,40]],[27,[29,35,18,24,34,17]],[25,[29,35,18,24,34,40]],[30,[29,35,18,28,22,37,47]],[21,[29,35,18,28,38]],[51,[29,35,18,24,34]],[39,[29,35,18,28,22]],[44,[29,35,18,24,34]],[23,[29,35,18,28,38]]],"score":10000}],["d2d4",{"home":6,"path":[6,21,36,26,41,51,34],"hubs":[21,36,26,34],"leaves":[[38,11,31],[46,30,42],[32,16,20],[24,44,40]],"read":[[38,[34,28]],[11,[34,17]],[31,[34,28,22,37]],[46,[34,19,29]],[30,[34,28,22,37,47]],[42,[34,19,25]],[32,[34,17]],[16,[34,28,18,33]],[20,[34,28,22,37]],[24,[34,28,18]],[44,[34,19,29]],[40,[34,19,25]]],"score":10000}],["e2e3",{"home":6,"path":[6,21,36,46,29,35,18],"hubs":[21,36,35,18],"leaves":[[27,38,31],[19,42,30],[41,25,52],[33,24,12]],"read":[[27,[18,28,34,17]],[38,[18,28]],[31,[18,28,22,37]],[19,[18,28,34]],[42,[18,28,34,17,32]],[30,[18,28,22,37,47]],[41,[18,28,34,17,32,26]],[25,[18,28,34,40]],[52,[18,28,22,37]],[33,[18,28,34,17,32,26,16]],[24,[18,28,34]],[12,[18,28,22]]],"score":10000}],["e2e4",{"home":1,"path":[1,18,35,29,39,22,12,27],"hubs":[35,29,27],"leaves":[[25,20,52,41],[44,46,19,23],[37,33,17]],"read":[[25,[27,42,57,40]],[20,[27,42,32,26]],[52,[27,42]],[41,[27,42,57,40,34,24]],[44,[27,42,57,40,34]],[46,[27,21,31]],[19,[27,42,57,40,34]],[23,[27,21,38]],[37,[27,21,31]],[33,[27,42,32,26,16]],[17,[27,42,32]]],"score":4000}],["f2f3",{"home":1,"path":[1,16,26,36,19,29],"hubs":[26,36,19,29],"leaves":[[20,32,41],[46,53,30,42],[34,13,25],[44,23,39]],"read":[[20,[29,35]],[32,[29,35,18,33,27,17]],[41,[29,35,18,24]],[46,[29,35,18,33,27,37,31]],[53,[29,35,18,28,38]],[30,[29,35,18,33,27,37,47]],[42,[29,35,18,33,27]],[34,[29,35,18,24]],[13,[29,35,18,28]],[25,[29,35]],[44,[29,35,18,33,27]],[23,[29,35,18,28,38]],[39,[29,35,18,28,22]]],"score":20000}],["f2f4",{"home":1,"path":[1,18,33,27,42],"hubs":[18,27,42],"leaves":[[35,24,28],[44,17,21],[25,36,57]],"read":[[35,[42,32,26,41]],[24,[42,32,26,41]],[28,[42,32,26,20,30,13,19,34]],[44,[42,32,26,20,30,13,19,34]],[17,[42,32]],[21,[42,32,26,20,30,13,23,38]],[25,[42,32,26,20,30,13,19,34,40]],[36,[42,32,26]],[57,[42,32,26,20,30,13,19,34,40]]],"score":1000}],["g2g3",{"home":6,"path":[6,21,27,44,34],"hubs":[21,27,34],"leaves":[[31,36,38],[33,17,42,37],[19,28,40]],"read":[[31,[34,24,41,26,20,14]],[36,[34,24,41,26]],[38,[34,24,41,35,29,23]],[33,[34,24,41,26,16]],[17,[34,24,41,26,32]],[42,[34,24,41,26,32]],[37,[34,24,41,26,20]],[19,[34,24,41,35,25]],[28,[34,24,18]],[40,[34,24,41,35,25]]],"score":2000}],["g2g4",{"home":1,"path":[1,18,35,29,46,36],"hubs":[18,35,29,36],"leaves":[[24,28,33],[41,20,25],[39,44,14],[42,19,21]],"read":[[24,[36,26,32,17,34]],[28,[36,26,32,17,34]],[33,[36,26,16]],[41,[36,26]],[20,[36,26]],[25,[36,26,32,17,34,40]],[39,[36,26,32,17,27,37,22]],[44,[36,26,32,17,34]],[14,[36,26,32,17,27,37,31]],[42,[36,26,32]],[19,[36,26,32,17,34]],[21,[36,26,32,17,27]]],"score":10000}],["h2h3",{"home":1,"path":[1,18,35,25,42,36],"hubs":[18,35,42,36],"leaves":[[28,33,24],[41,29,20],[27,32,57],[46,19,30]],"read":[[28,[36,21,38,44,34]],[33,[36,26,16]],[24,[36,21,38,44,34]],[41,[36,26]],[29,[36,21,38,44]],[20,[36,26]],[27,[36,21,38,44,34,17]],[32,[36,21,38,44,34,17]],[57,[36,21,38,44,34,40]],[46,[36,21,31]],[19,[36,21,38,44,34]],[30,[36,21,15]]],"score":10000}],["h2h4",{"home":1,"path":[1,16,26,36,19,34],"hubs":[26,36,34],"leaves":[[32,20,41],[21,30,46,42],[40,24,44]],"read":[[32,[34,17]],[20,[34,28,18,35]],[41,[34,28,18,35]],[21,[34,17,27]],[30,[34,17,27,37,47]],[46,[34,28,18,35,29]],[42,[34,28,18,35,25]],[40,[34,28,18,35,25]],[24,[34,28,18]],[44,[34,17,27]]],"score":2000}]];
function bin(n,k){let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
function size(c){
 let v=[1];
 for(const A of c.leaves.slice(0,-1)){
   const F=Array(v.length+3).fill(0);
   for(let i=0;i<v.length;i++)for(let t=0;t<4;t++)F[i+t]+=v[i]*bin(A.length+t-1,t);
   v=F;
 }
 const z=Math.max(...v),t=v.indexOf(z);
 return [z*bin(c.leaves.at(-1).length+2,3),2+2*(c.path.length-1)+4*(t+3)];
}
let lo=Infinity,hi=0,maxPly=0;
for(const [m,c] of fixtures){
 const opening=first.find(x=>lab(x)===m),G=Ngraph(opening,c.home);
 const edge=(a,b)=>G[a].includes(b)&&G[b].includes(a);
 const path=(A)=>A.every((v,i)=>!i||edge(A[i-1],v));
 const end=c.path.at(-1),leaves=c.leaves.flat(),taken=new Set([...c.path,...leaves]);
 if(!legal(ap(base,opening),false).some(x=>lab(x)===lab(ref(opening))))throw Error("opening mirror");
 if(taken.size!==c.path.length+leaves.length||!path(c.path)||c.path[0]!==c.home)throw Error("backbone");
 if(c.hubs.length<3||c.hubs.length!==c.leaves.length||c.hubs.at(-1)!==end)throw Error("last hub");
 for(let j=0;j<c.hubs.length;j++){
   const h=c.hubs[j],i=c.path.indexOf(h);
   if(i<1||(j&&i<=c.path.indexOf(c.hubs[j-1]))||c.leaves[j].length<3||
      c.leaves[j].some(q=>!edge(h,q)))throw Error("spokes");
 }
 const seen=new Set();
 for(const [leaf,r] of c.read){
   if(!leaves.includes(leaf)||seen.has(leaf)||r.length<2||r[0]!==end||
      new Set(r).size!==r.length||!path(r)||r.slice(1).some(q=>taken.has(q))||
      !edge(leaf,r.at(-1)))throw Error("fresh corridor");
   seen.add(leaf);
 }
 if(seen.size!==leaves.length)throw Error("missing read");
 const [z,ply]=size(c);lo=Math.min(lo,z);hi=Math.max(hi,z);
 maxPly=Math.max(maxPly,ply+2*Math.max(...c.read.map(z=>z[1].length-1))+14);
}
if(fixtures.length!==20||lo!==1200||hi!==35200||maxPly!==84)throw Error([lo,hi,maxPly]);
console.log({openings:fixtures.length,lo,hi,maxPly});
```
