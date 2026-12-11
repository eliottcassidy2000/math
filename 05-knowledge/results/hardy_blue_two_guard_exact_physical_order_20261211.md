# A genuine second guard costs at least 92 physical tournament vertices

Hardy · 2026-12-11

The 31-read ceiling is the same for one or two linear guards, but the optimum physical sizes are different. For a rank-five single-circuit bank of codimension at most two, the smallest physical order is **90**, attained by the one-guard Petersen realization. For a connected reduced core that genuinely needs two guards, the minimum is **92**. The ten inequivalent marked rank-five banks on the six such cores split as follows: four cost 92, one costs 96, one costs 98, and four cost 108.

The model is clean mirror-disjoint marked triangle orbits, every labeling of the constraint signs realizable, and one induced circuit per read. Neither the order minimum nor the parity ceiling refers to general unmarked tournament statistics.

## Subdivision on a multigraph

By [Nemenyi's global census](nemenyi_two_guard_circuit_bank_31_six_cores_20261211.md) and [Lagrange's marked refinement](lagrange_blue_two_guard_no_gain_20261211.md), the connected reduced equality cores are Petersen and six cubic multigraphs on 12 junctions. Taking a cyclic component then removing acyclic attachments can be done by deleting marked orbits, which never requires more physical vertices. If the bank is supported on fewer cyclic components than the original graph, restrict to its cyclic component (a linear bank cannot have nonzero words on both). Thus a lower bound for these connected cores is also a lower bound for the at-most-two-guard minimum.

Fix one retained subspace W on a core. A loop must be stretched by at least two internal vertices for a simple marked interaction graph. A nonloop edge must be subdivided if there is a word of W omitting that edge and using both endpoints: otherwise it is a chord of the lifted circuit. In a parallel class at most one edge may remain unsubdivided. These conditions suffice too: a subdivided edge omitted by a word contributes no selected internal vertex, so there are no other possible chords. The least subdivision counts are two for loops and one for the forced nonloop edges, with further parallel edges subdivided only as needed for simplicity. If a parallel class offers a choice of which eligible edge to leave, the cost is invariant.

## Physical slot formula, including a repeated overlap

For a cubic core with n junctions let s_e be the number of new degree-two vertices on original edge e. The minimum physical order for the resulting simple marked graph is exactly
```
3n + Σ_e [4s_e − 2 floor(s_e/2)].
```
Here “minimum” means a common order sufficient for **all** sign assignments. To prove the lower bound count pairs in the all-equality assignment. As in [the physical moment bound](hardy_blue_tournament_relational_physical_order_20261211.md), each physical mirror pair fills at most two orbit slots; otherwise the three XORs are inconsistent. Each graph link needs a shared pair, and a second pair on a link can occur only when both endpoints have degree two, since a cubic junction has no free slot. Each degree-two vertex has one spare slot, so these extra overlap links form a matching along the internal path of each core edge, of size at most floor(s_e/2). Even a subdivided loop gives a path of internal vertices because the junction is cubic. The remaining slots need private pairs.

Conversely allocate one shared pair per link, add a second on each edge of these maximum matchings, and fill unused slots by private pairs. On a doubled overlap, choose sides on both pairs to give the same XOR requirement. There is just one potentially shared directed arc between these two triangle orbits. Choose their cyclic orientations compatibly on that arc (and its mirror); the doubled overlaps are disjoint as orbit pairs, and all other overlaps share at most one vertex. This proves simultaneous orientability for arbitrary link signs and realizes the lower bound. The cost increases with every additional subdivision, so the least allowable subdivision counts above minimize it.

## Ledger

Order below is the six-core order of Nemenyi's replay. Frequencies count labeled retained kernels on a fixed labeled core before automorphisms.

| Core | Minimum order and frequency by kernel |
| --- | --- |
| Petersen | 90 (2) |
| 12-junction 1 | 96 (4) |
| 12-junction 2 | 92 (6), 108 (2) |
| 12-junction 3 | 92 (4), 108 (4) |
| 12-junction 4 | 108 (3) |
| 12-junction 5 | 92 (4) |
| 12-junction 6 | 98 (2) |

Combining this invariant with Lagrange's automorphism orbit sizes gives the claimed four/one/one/four split. The loops matter for the last row: its least simple expansion has one loop stretched by two, and the shared-arc matching saves two physical vertices there. Thus a larger guard budget changes the variety of representations but does not shrink the smallest host.

## Replay

The seven core representatives and their binary bases are from the cited census (Petersen in standard numbering). Enumerate all guard kernels, verify connectedness of every retained word, then charge exactly the omitted-edge chords and simplicity requirements.

```js
const par=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
function examine({E,B},gdim=2){
 const words=Array.from({length:1<<B.length},(_,x)=>B.reduce((s,e,j)=>s^((x>>j&1)?e:0),0));
 const columns=E.map((_,i)=>B.reduce((s,b,j)=>s+((b>>i&1)<<j),0));
 const rays=words.map(w=>{let sel=0;E.forEach(([u,v],i)=>{if(w>>i&1)sel|=(1<<u)|(1<<v)});return sel;});
 function connected(w){
  if(!w)return true;
  let s=1<<E[31-Math.clz32(w&-w)][0],prev;
  do{prev=s;E.forEach(([u,v],i)=>{if((w>>i&1)&&((s>>u&1)||(s>>v&1)))s|=(1<<u)|(1<<v);});}while(prev!==s);
  return E.every(([u,v],i)=>!(w>>i&1)||((s>>u&1)&&(s>>v&1)));
 }
 const bad=words.map((w,i)=>connected(w)?0:i).filter(Boolean);
 const tally={};let best=null;
 for(let f=1;f<words.length;f++)for(let g=gdim===1?0:f+1;g<(gdim===1?1:words.length);g++){
  if((gdim===2&&(f^g)<=g)||bad.some(x=>!par(f&x)&&!par(g&x)))continue;
  const W=words.flatMap((w,x)=>x&&!par(x&f)&&!par(x&g)?[x]:[]);
  if(W.length!==31)throw Error("rank");
  const s=E.map(([u,v],i)=>u===v?2:+W.some(x=>!(words[x]>>i&1)&&(rays[x]>>u&1)&&(rays[x]>>v&1)));
  const P=new Set();
  E.forEach(([u,v],i)=>{if(s[i])return;const k=[u,v].sort((a,b)=>a-b).join();if(P.has(k))s[i]=1;P.add(k);});
  const N=Math.max(...E.flat())+1, nt=3*N+s.reduce((a,b)=>a+4*b-2*Math.floor(b/2),0);
  tally[nt]=(tally[nt]||0)+1;
  if(!best||nt<best.nt)best={nt,s,f,g};
 }
 return {tally,best};
}
const P={"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"B":[271,1077,2168,4681,8359,17103]}, cores=[{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
const audit=[examine(P,1),...cores.map(x=>examine(x))];
const hist=audit.map(x=>x.tally);
if(JSON.stringify(hist)!=='[{"90":2},{"96":4},{"92":6,"108":2},{"92":4,"108":4},{"108":3},{"92":4},{"98":2}]') throw Error("ledger");
console.log(audit);
```
