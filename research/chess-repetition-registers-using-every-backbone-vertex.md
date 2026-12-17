# Every backbone vertex can write: 8,416 to 1,029,584 live chess histories

This extends the [three-hub, fresh-corridor construction](https://github.com/eliottcassidy2000/math/blob/2160c5798d913163388b0994f1fa992aad50a32a/research/chess-repetition-history-registers-with-fresh-read-corridors.md). Verified fixtures give at least **8,416** distinguishable live histories at a single clocked endpoint after each of the twenty openings, and **1,029,584** after 1.d3. The current repetition count is fixed at four. The respective extra bit lower bounds are **14 and 20**. These are lower bounds, not optimality or forced fortress results.

## Why small registers must not be discarded

Allow every vertex on a simple paired-knight backbone, including home, to write up to three excursions. A one-leaf register still contributes the factor `1+z+z²+z³`. Home starts with one count at the end of the mirrored openings, just like a later backbone vertex on its first arrival. The preceding initial and one-ply positions are distinct from all post-opening paired-knight positions: either a frozen opening piece is still at its old square or, for a one-step pawn opening, was at its old square; in the knight-opening cases the moved knight is frozen and is not the register knight. Therefore writing three times at home remains safe. No backbone position occurs more than four times, and no intermediate directed paired edge occurs more than three times. The final vertex writes exactly three times, and the total of all earlier writes is fixed at q.

With dᵢ leaves at vertex i, the count is
```
binom(d_last+2,3) [z^q] ∏_(i<last) Σ_(t=0)^3 binom(d_i+t−1,t) z^t
```
A leafless vertex contributes 1. Leaves are assigned to one write location even if several are geometrically possible. Every distinct word in this coefficient has a different named-leaf count. The fresh corridor to a leaf and the shuttle from its fresh parent distinguish differing counts as in the earlier construction: at most four visits to the parent, never revisit the final hub, and the larger leaf count reaches five first. Optional draws are not claimed. All suffixes finish by ply 112, before the [75-move boundary](https://handbook.fide.com/chapter/E012023).

This is exact coefficient extraction across a marked overlap: keeping a common elapsed-time grade does not merge distinct named responses. The reader searches the connected component left over after removing all preparation vertices except the endpoint; the residue of that deletion, not just the number of free squares, is what lets the same bank be read. The fixture search is heuristic, the following finite verifier is deterministic.

## Replay

Append the definitions from the [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md) through `const first=legal(base,true)`, then the following. The printed maximum is for the displayed fixtures only.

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
function bin(n,k){let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
const data=[{"name":"b1a3","home":6,"P":[6,21,36,26,32,17,34],"L":[[23],[38,31],[30,46],[41,20],[42],[27],[19,24,44]],"rd":[[23,[34,28,18,35,29]],[27,[34,28,18,33]],[38,[34,28]],[31,[34,28,22,37]],[42,[34,28,18,35,25]],[19,[34,28,18,35,25]],[30,[34,28,22,37,47]],[46,[34,28,18,35,29]],[41,[34,28,18,35]],[20,[34,28,18,35]],[24,[34,28,18]],[44,[34,28,18,35,29]]],"z":94950,"q":11},{"name":"b1c3","home":6,"P":[6,23,29,35,41,26],"L":[[21],[38],[19,44,46,39],[25,20],[24],[16,36]],"rd":[[21,[26,32,17,27]],[38,[26,32,17,34,28]],[19,[26,32,17,34]],[44,[26,32,17,34]],[46,[26,32,17,27,37,31]],[39,[26,32,17,34,28,22]],[25,[26,32,17,34,40]],[20,[26,32,17,27,37]],[24,[26,32,17,34]],[16,[26,32,17,27,33]],[36,[26,32,17,27,37,47,30]]],"z":14948,"q":9},{"name":"g1f3","home":1,"P":[1,18,24,34,28,22,37],"L":[[16],[33,35],[41],[40,17,19,44],[38],[39],[20,31,47]],"rd":[[16,[37,27,42,32,26]],[33,[37,27]],[35,[37,27,42,25]],[41,[37,27,42,32,26]],[40,[37,27,42,25]],[17,[37,27,42,32]],[19,[37,27,42,25]],[44,[37,27]],[38,[37,27,42,36,46,29,23]],[39,[37,27,42,36,46,29]],[20,[37,27,42,32,26]],[31,[37,27,42,36,46]],[47,[37,27,42,36,30]]],"z":132850,"q":10},{"name":"g1h3","home":1,"P":[1,18,35,29,19,36,42],"L":[[16],[24,33,28],[41],[44,46,39],[25],[21,30],[32,57]],"rd":[[16,[42,27,37,20,26]],[24,[42,27,17,34]],[33,[42,27]],[28,[42,27,17,34]],[25,[42,27,17,34,40]],[41,[42,27,37,20,26]],[44,[42,27,17,34]],[46,[42,27,37,31]],[39,[42,27,37,22]],[21,[42,27]],[30,[42,27,37,20]],[32,[42,27,17]],[57,[42,27,17,34,40]]],"z":158232,"q":11},{"name":"a2a3","home":1,"P":[1,18,24,34,28,22,37,31,21,36],"L":[[],[8,33],[41],[44],[38],[39],[27,20],[46],[],[19,26]],"rd":[[8,[36,42,25]],[33,[36,42,48]],[41,[36,42,25,35]],[19,[36,42,25]],[44,[36,42,25,35,29]],[38,[36,42,25,35,29,23]],[39,[36,42,25,35,29]],[27,[36,42,32,17]],[20,[36,42,25,35]],[46,[36,42,25,35,29]],[26,[36,42,32]]],"z":55040,"q":12},{"name":"a2a4","home":1,"P":[1,16,33,48,42,36,46,29],"L":[[18],[26],[27],[],[25,57],[19,21,30],[31],[44,23,39]],"rd":[[18,[29,35]],[26,[29,35,41]],[27,[29,35,20,37,22,28,34,17]],[25,[29,35,20,37,22,28,34,40]],[57,[29,35,20,37,22,28,34,40]],[19,[29,35,20,37,22,28,34]],[21,[29,35,20,37,22,28,38]],[30,[29,35,20]],[31,[29,35,20,37]],[44,[29,35,20,37,22,28,34]],[23,[29,35,20,37,22,28,38]],[39,[29,35,20,37,22]]],"z":75750,"q":10},{"name":"b2b3","home":6,"P":[6,23,38,28,18,33,16,26,36],"L":[[21],[29],[44],[22],[24,35],[27],[],[32,9,20],[42,30]],"rd":[[21,[36,46,31]],[29,[36,19]],[44,[36,19,34]],[22,[36,46,31,37]],[24,[36,19,34]],[35,[36,19,25]],[27,[36,46,31,37]],[32,[36,19,34,49]],[9,[36,19]],[20,[36,46,31,37]],[42,[36,19,25]],[30,[36,46,31,37,47]]],"z":112480,"q":12},{"name":"b2b4","home":1,"P":[1,16,26,32,42,27,21,36,30,20],"L":[[18],[],[9,41],[49],[57],[17,44],[38,31],[19,46],[47],[35]],"rd":[[18,[20,37,22,28,34,24]],[9,[20,37,22,28,34,24]],[41,[20,37,22,28,34,24]],[17,[20,37,22,28,34]],[49,[20,37,22,28,34]],[57,[20,37,22,28,34,40]],[44,[20,37,22,28,34]],[38,[20,37,22,28]],[31,[20,37]],[19,[20,37,22,28,34]],[46,[20,37,22,39,29]],[47,[20,37]],[35,[20,37,22,39,29]]],"z":333736,"q":14},{"name":"c2c3","home":6,"P":[6,23,29,35,41,26,20],"L":[[21],[38],[44,46,39],[25],[24],[16,32],[10,37]],"rd":[[21,[20,30,36,19,34,17,27]],[38,[20,30,36,19,34,28]],[44,[20,30,36,19,34]],[46,[20,30,36]],[39,[20,30,36,19,34,28,22]],[25,[20,30,36,19,34,40]],[24,[20,30,36,19,34]],[16,[20,30,36,19,34,17,27,33]],[32,[20,30,36,19,34,17]],[10,[20,30,36,19,34,17,27]],[37,[20,30,36,19,34,17,27]]],"z":30300,"q":10},{"name":"c2c4","home":6,"P":[6,23,29,39,22,37,27],"L":[[21],[38],[19,35],[],[28],[20,31,47],[17,10]],"rd":[[21,[27,42,36]],[38,[27,44]],[19,[27,42,25]],[35,[27,42,25]],[28,[27,33,18]],[20,[27,42,36,30]],[31,[27,42,36,46]],[47,[27,42,36,30]],[17,[27,42,32]],[10,[27,33,16]]],"z":8416,"q":9},{"name":"d2d3","home":1,"P":[1,18,35,29,46,36,51],"L":[[16,11],[24,33,28],[25,20],[44,23,39],[31],[42,30],[41,57]],"rd":[[16,[51,34,17,32,26]],[11,[51,34,17]],[24,[51,34]],[33,[51,34,17,27]],[28,[51,34]],[25,[51,34,40]],[41,[51,34,17,32,26]],[20,[51,34,17,32,26]],[44,[51,34]],[23,[51,34,17,27,21,38]],[39,[51,34,17,27,37,22]],[31,[51,34,17,27,21]],[42,[51,34,17,32]],[30,[51,34,17,27,37,47]],[57,[51,34,40]]],"z":1029584,"q":12},{"name":"d2d4","home":6,"P":[6,21,36,26,41,51,34],"L":[[23],[11,38,31],[42,30,46],[16,32,20],[24],[],[19,44]],"rd":[[23,[34,28,22,39,29]],[11,[34,17]],[38,[34,28]],[31,[34,28,22,37]],[42,[34,40,25]],[19,[34,40,25]],[30,[34,28,22,37,47]],[46,[34,28,22,39,29]],[16,[34,28,18,33]],[32,[34,17]],[20,[34,28,22,37]],[24,[34,28,18]],[44,[34,28,22,39,29]]],"z":89864,"q":10},{"name":"e2e3","home":6,"P":[6,21,36,46,29,35,18],"L":[[12],[27,31],[42,30],[52],[23,19,39],[25,41],[24,33]],"rd":[[12,[18,28,22]],[23,[18,28,38]],[27,[18,28,34,17]],[31,[18,28,22,37]],[42,[18,28,34,17,32]],[19,[18,28,34]],[30,[18,28,22,37,47]],[52,[18,28,22,37]],[39,[18,28,22]],[25,[18,28,34,40]],[41,[18,28,34,17,32,26]],[24,[18,28,34]],[33,[18,28,34,17,32,26,16]]],"z":196072,"q":11},{"name":"e2e4","home":1,"P":[1,18,35,52,46,29],"L":[[16],[24,33],[25,41,20],[42,37],[31],[19,44,23,39]],"rd":[[16,[29,12,27,17,32,26]],[24,[29,12,27,17,34]],[33,[29,12,27]],[25,[29,12,27,17,34,40]],[41,[29,12,27,17,32,26]],[20,[29,12,27,17,32,26]],[42,[29,12,27,17,32]],[37,[29,12,27]],[31,[29,12,27,21]],[19,[29,12,27,17,34]],[44,[29,12,27,17,34]],[23,[29,12,27,21,38]],[39,[29,12,22]]],"z":106420,"q":9},{"name":"f2f3","home":1,"P":[1,16,26,20,30,13,19,34],"L":[[18],[33],[32],[35,37],[47],[23],[36,25,29],[28,40,17]],"rd":[[18,[34,24]],[33,[34,44,27]],[32,[34,44,27,42]],[36,[34,44,27,42]],[35,[34,24,41]],[37,[34,44,27]],[47,[34,44,38,53]],[28,[34,44,38]],[23,[34,44,38]],[25,[34,44,27,42]],[29,[34,44]],[40,[34,44,27,42,57]],[17,[34,44,27]]],"z":281200,"q":12},{"name":"f2f4","home":1,"P":[1,18,35,25,42,36],"L":[[16],[24,33,28],[41,20],[],[32,57],[19,53,30,46]],"rd":[[16,[36,26]],[24,[36,21,27,17,34]],[33,[36,21,27]],[28,[36,21,27,17,34]],[41,[36,26]],[20,[36,26]],[19,[36,21,27,17,34]],[32,[36,21,27,17]],[57,[36,21,27,17,34,40]],[53,[36,21,38]],[30,[36,21,38,23,13]],[46,[36,21,31]]],"z":30700,"q":8},{"name":"g2g3","home":6,"P":[6,23,38,21,36,26,16,33,27],"L":[[],[29],[28],[31],[19,30],[32,41],[],[18],[44,42,37]],"rd":[[29,[27,17,34,40,25,35]],[28,[27,17,34]],[44,[27,17,34]],[31,[27,17,34,40,25,35,20,14]],[42,[27,17,34,40,25]],[19,[27,17,34,40,25]],[30,[27,17,34,40,25,35,20]],[32,[27,17]],[41,[27,17,34,24]],[18,[27,17,34,24]],[37,[27,17,34,40,25,35,20]]],"z":37560,"q":10},{"name":"g2g4","home":1,"P":[1,18,24,34,19,29,46,31],"L":[[16],[33,35,28],[41],[40,17,44],[25,36],[39],[],[14,21]],"rd":[[16,[31,37,20,26]],[33,[31,37,27]],[35,[31,37,20]],[28,[31,37,22]],[41,[31,37,20,26]],[40,[31,37,27,42,57]],[17,[31,37,27,42,32]],[44,[31,37,27]],[25,[31,37,27,42]],[36,[31,37,20,26]],[14,[31,37,20]],[39,[31,37,22]],[21,[31,37,27]]],"z":158232,"q":11},{"name":"h2h3","home":1,"P":[1,18,35,25,42,36],"L":[[16],[24,28],[41,20,29],[40,19],[32,27],[30,46]],"rd":[[16,[36,26]],[24,[36,21,38,44,34]],[28,[36,21,38,44,34]],[41,[36,26]],[20,[36,26]],[29,[36,21,38,44]],[40,[36,21,38,44,34]],[19,[36,21,38,44,34]],[32,[36,21,38,44,34,17]],[27,[36,21,38,44,34,17]],[30,[36,21,15]],[46,[36,21,31]]],"z":55324,"q":10},{"name":"h2h4","home":1,"P":[1,16,26,36,19,34],"L":[[18],[33],[32,41,20],[21,30,46],[25],[40,17,44]],"rd":[[18,[34,24]],[33,[34,28,22,37,27]],[32,[34,28,22,37,27,42]],[41,[34,24]],[20,[34,28,38,23,29,35]],[21,[34,28,22,37,27]],[30,[34,28,22,37,47]],[46,[34,28,38,23,29]],[25,[34,28,22,37,27,42]],[40,[34,28,22,37,27,42,57]],[17,[34,28,22,37,27]],[44,[34,28,22,37,27]]],"z":42970,"q":9}];
let min=Infinity,max=0,maxPly=0;
for(const {name,home,P,L,rd,z,q} of data){
 const o=first.find(m=>lab(m)===name), D=Ngraph(o,home);
 const edge=(a,b)=>D[a].includes(b)&&D[b].includes(a);
 const path=A=>A.every((j,i)=>!i||edge(A[i-1],j));
 const leaves=L.flat(),old=new Set([...P,...leaves]);
 if(!legal(ap(base,o),false).some(m=>lab(m)===lab(ref(o)))||P[0]!==home||L.length!==P.length||old.size!==P.length+leaves.length||!path(P))throw Error("setup "+name);
 if(L.some((A,i)=>A.some(j=>!edge(P[i],j))))throw Error("spoke "+name);
 const seen=new Set();
 for(const [j,R] of rd){
  if(!leaves.includes(j)||seen.has(j)||R[0]!==P.at(-1)||R.length<2||new Set(R).size!==R.length||R.slice(1).some(k=>old.has(k))||!path(R)||!edge(R.at(-1),j))throw Error("read "+name);
  seen.add(j);
 }
 if(seen.size!==leaves.length)throw Error("read incomplete "+name);
 let pol=[1];
 for(let i=0;i<L.length-1;i++){
  const d=L[i].length;if(!d)continue;
  const k=3,a=Array(pol.length+k).fill(0);
  for(let t=0;t<=k;t++)for(let j=0;j<pol.length;j++)a[j+t]+=bin(d+t-1,t)*pol[j];
  pol=a;
 }
 if(!L.at(-1).length||pol[q]*bin(L.at(-1).length+2,3)!==z)throw Error("coefficient "+name);
 min=Math.min(z,min);max=Math.max(z,max);
 maxPly=Math.max(maxPly,2+2*(P.length-1)+4*(q+3)+2*Math.max(...rd.map(([j,R])=>R.length-1))+14);
}
if(new Set(data.map(x=>x.name)).size!==20||min!==8416||max!==1029584||maxPly>=150)throw Error("summary");
console.log({min,max,maxPly});
```
