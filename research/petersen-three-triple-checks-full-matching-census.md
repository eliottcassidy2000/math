# Three off-edge third labels: the complete Petersen orientation census

The [shared off-cycle third label construction](https://github.com/eliottcassidy2000/math/blob/db23b5a4b783073ff5a85863a3a7bb05a31d55b8/research/petersen-three-triple-checks-preserve-distance-and-orient.md) used three alternating edges of a hexagon. There is a second common-label family, and there are more possibilities if third labels vary. This is a parity-code result, not a calibration of the [actual 30-wrap support bank](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md).

Use the Petersen graph on the ten two-subsets of a five-set, with an edge for disjointness. Start from its 15 edge XORs. Replace exactly three distinct edge XORs by triple XORs, retaining each pair of endpoints and adding an arbitrary vertex not on that edge. The target is all ten absolute bits under one bad report.

**Necessary geometry.** The three replaced edges have to form a matching. If two meet at v, take the assignment that is 1 everywhere except v. Its ordinary word is the three-edge star at v. Both incident replacements turn off their own star bits (their third labels are not v). The remaining replacement can increase weight by at most one, so the resulting word has weight at most two. An all-ones input has weight exactly three under any three replacements, so every successful code has distance exactly three.

**Complete census.** For each matching, classify the induced graph on its six endpoints by its sorted degree sequence. The last three columns count successful assignments, distinguishing the chosen third label at each edge, but not ordering the selected edges themselves.

| Endpoint degrees | Matchings | One distinct third | Two distinct thirds | Three distinct thirds |
|---|---:|---:|---:|---:|
| 111111 | 5 | 20 | 420 | 1880 |
| 111223 | 60 | 0 | 480 | 4440 |
| 122223 | 60 | 0 | 240 | 3840 |
| 222222 | 20 | 80 | 1200 | 3280 |

In particular a common off-endpoint third label works **exactly** for the 20 alternating hexagon matchings and the five induced matchings. In either family all four off-endpoint vertices work. The five induced matchings are the [missing-color classes](https://github.com/eliottcassidy2000/abstract-structures/blob/1cc599e5cc81d8bff29edc942a0f848507a0d202/abstract-concepts/odd-cycle-missing-color-triangle-petersen-fault-reads.md): fixing the omitted element pairs up the six two-subsets of the remaining four elements by complementation, and there are no other adjacencies among those six vertices. So a common third label need not be attached to a six-cycle.

**Direct proof for the missing-color family.** With a common third label turned on, the new weight is r+3−2t, where r is the old cut size and t counts selected edges crossing the cut. For r=0 or r≥6 the assertion follows immediately. The cuts of size 3 or 4 isolate a singleton or an adjacent pair, respectively, by degree three and girth five. Neither can cross enough matching edges to fail. The cuts of size 5 isolate a three-vertex path or a pentagon (apply r=3s−2e on the smaller shore). Crossing all three induced matching edges would pick out three pairwise nonadjacent endpoints on the smaller shore. Neither a three-vertex path nor a pentagon has an independent set of size three.

**No fixed read can be discarded in either common-label family.** Every query still has an endpoint other than the common third label z. Its singleton input has read weight exactly three, because only z can add an incidence to a singleton in the new bank. Thus dropping that query puts a pair at distance two or less. This is fixed-bank sharpness within the supplied carrier, not a lower bound for unrelated parity query families.

**Replay.** A linear code corrects one error iff every nonzero input gives weight at least 3. Only original cuts of size at most five need testing, since at most three coordinates change; this leaves 123 input masks, counting the all-ones input.

```js
const v=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) v.push(1<<i|1<<j);
const E=[];
for(let i=0;i<10;i++) for(let j=i+1;j<10;j++) if(!(v[i]&v[j])) E.push([i,j]);
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
const L=[];
for(let s=1;s<1024;s++){
 const x=E.reduce((m,[u,v],k)=>m|((((s>>u)^(s>>v))&1)<<k),0);
 if(pop(x)<6)L.push([s,x]);
}
const T={};
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++){
 const z=E[i].concat(E[j],E[k]);
 if(new Set(z).size!==6)continue;
 const Q=E.filter(([u,v])=>z.includes(u)&&z.includes(v));
 const key=z.map(u=>Q.filter(e=>e.includes(u)).length).sort().join("");
 const row=T[key]??=[0,0,0,0];row[0]++;
 for(let a=0;a<10;a++)if(!E[i].includes(a))
 for(let b=0;b<10;b++)if(!E[j].includes(b))
 for(let c=0;c<10;c++)if(!E[k].includes(c))
  if(L.every(([s,x])=>pop(x^((s>>a&1)<<i)^((s>>b&1)<<j)^((s>>c&1)<<k))>=3))
   row[new Set([a,b,c]).size]++;
}
const expected={111111:[5,20,420,1880],111223:[60,0,480,4440],
 122223:[60,0,240,3840],222222:[20,80,1200,3280]};
if(L.length!==123||JSON.stringify(T)!==JSON.stringify(expected))throw Error("census");
```

For Collatz, this expands the concrete support search: insist on a matching of replaced edges, not necessarily a hexagon, and do not discard two of the matching types if their third labels vary. Even a successful support layout still needs actual products and raw bit calibration on the merger progression.
