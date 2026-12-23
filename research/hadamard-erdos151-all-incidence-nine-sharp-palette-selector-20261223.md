# Erdős #151: all palettes of maximum vertex triangle incidence NINE admit a selector

**Theorem.** Let H be any finite 3-uniform hypergraph with each vertex in at most nine allowed triples. There is a red/blue coloring of all unordered pairs of its vertex set such that no triple of H is monochromatic.

This advances the independently replicated [max-eight theorem](hadamard-erdos151-all-incidence-eight-palette-selector-three-anchor-20261223.md) and combines the [unified tight Hall tariff](hadamard-erdos151-incidence-nine-unified-four-page-tight-tariff-20261223.md), [five-port closure](hadamard-erdos151-max-nine-overloaded-five-port-pair-repair-20261223.md), and a single exact named three-anchor replay. The last remaining dense case reduces to a six-site selector with one pinned exterior pair. We independently replay all old and new over-tariff type exclusions below, in induction order, so the proof does not assume a future type is absent. **This is a restricted palette theorem, not unrestricted #151.**

## 1. Reductions and notation

In an inclusion-minimal nonselector, every used pair has codegree at least 2 and every nonempty link has a failing fixed-color extension. In fact every nontrivial connected link component must fail: remove its triangles, color the rest, and extend its own incidence variables (which appear in no other component). Since the smallest failing link has six edges, at max incidence nine every nonempty link in such a counterexample is connected. Disconnected N24 is removed.

The exact local catalogs from the preceding notes leave 14 old exceptional types O0 through O13 and 26 new connected nine-edge types N0 through N26 except N24 (all their edges and degrees are included in the executable atlas below). The general endpoint tariff excludes a minimal counterexample unless it has one of these eleven **offending types**:
  O0,O1,N0,N1,N2,N3,N5,N6,N7,N8,N9.
Here the degree-d link port at each end of a higher pair is safe if its number of heavyweight neighbors is at most 6-d. The page price (2+t)/12 and cubic 1/3 work together; tight Hall components split EXACTLY into pure cubic physical clauses or four-regular signed two-triangle clauses, solved by the established Heawood and signed Pfaffian criteria. The proof was given in the unified tariff note.

## 2. Exact two-anchor and three-anchor compiler

Select a high over-tariff port u in the link of a marked center v. Name anchors 0,1. Their codegree d is the number of COMMON allowed pages W, physically the SAME d sites at either end. Generate every possible hostile partner link chart by permuting these common sites and placing the other neighbors in all ways onto previously named noncommon exterior sites or new fresh sites. Fresh names are taken in order (no loss by permutations of previously unnamed sites). This is exhaustive even when outside names coincide. Deduplicate the complete triangle lists on the two anchors.

For a fixed coloring of the exterior pairs, each anchor separately has a set of possible binary incident vectors, projected to its d common-site bits x or y. The shared anchor pair can be red or blue, so the common triangles extend exactly when some x,y satisfy x&y=0 OR x|y=2^d-1. Enumerating all masks gives the exact two-anchor failing bank. This is a simultaneous test of the actual common register, not a test of independently relabeled link-isomorphism types.

For a hostile two-anchor chart try a third marked site w in W. Its link has known degrees and full neighbor lists at the two anchor ports. Every other vertex is classified by its two adjacency flags to those ports; the ones with a positive flag are the known named sites, and their positions are enumerated within the three flag classes 10,01,11. The remaining flag-00 sites may be treated as **distinct fresh sites** when testing universal extension: identifying one with an existing exterior site, not already in w's known neighbor list, can only specialize colors of the frozen exterior pairs. It does not identify two free w-spokes or a free spoke with an already fixed pair of the original chart. The link must not introduce new neighbors at either original anchor, since their lists are saturated. Thus the fresh-site chart covers every actual identification. If no compatible link exists, the two-anchor chart is physically impossible.

Test every admissible completion of w's link in the current atlas. For a frozen coloring after deleting 0,1,w, choose the spokes from w to exterior sites satisfying all w-triangles not touching 0 or 1, and require the resulting two-anchor exterior word to avoid its known finite failing bank. If so, reinsert 0,1 by its already computed extension. This tests genuine simultaneous three-anchor deletion, while enumerating only one small spare spoke register rather than a huge joint bitbank.

The implementation has one optimization: if the remaining w-link (after excluding 0,1) has at most five edges, it always extends any precoloring, so only frozen words which project to the failing bank of the two-anchor chart need examination. This follows by deleting at most one edge to make a <=5-edge simple graph bipartite (two disjoint odd cycles require >=6 edges, and two possible triangles on <=5 edges share an edge). A bipartition plus a phase flip solves any remaining one exceptional edge. For larger w-links, the implementation tests every exterior word (conservatively declines if the bitbank exceeds its explicit cap).

## 3. Executed exact elimination ledger

Each type is excluded before its name is removed from the atlas. The three five-page types are tested against the full atlas. All subsequent four-page types use only already proved exclusions. Every bad pair except those listed in the last step admits one common w such that ALL its physically compatible link completions universally extend.

```json
[
 {
  "id": "N1",
  "pair": 220,
  "bad": 0,
  "remain": 0
 },
 {
  "id": "N2",
  "pair": 220,
  "bad": 0,
  "remain": 0
 },
 {
  "id": "N3",
  "pair": 220,
  "bad": 0,
  "remain": 0
 },
 {
  "id": "O1",
  "pair": 318,
  "bad": 6,
  "tests": 114,
  "remain": 0,
  "partners": []
 },
 {
  "id": "O0",
  "pair": 315,
  "bad": 39,
  "tests": 557,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N7",
  "pair": 645,
  "bad": 4,
  "tests": 62,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N5",
  "pair": 549,
  "bad": 20,
  "tests": 238,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N8",
  "pair": 525,
  "bad": 20,
  "tests": 325,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N6",
  "pair": 501,
  "bad": 67,
  "tests": 753,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N9",
  "pair": 453,
  "bad": 42,
  "tests": 650,
  "remain": 0,
  "partners": []
 },
 {
  "id": "N0",
  "pair": 195,
  "bad": 121,
  "tests": 1472,
  "remain": 5,
  "partners": [
   "N0"
  ]
 }
]
```

The triple-test counts include tests made for anchors that did not ultimately resolve a chart, so they count actual work, not only final successful certificates. Five failing N0 pair charts remain after the common third-anchor method, and **all five have partner N0**. This is the key fact for the structural finish. The independent Fermat, Kaczynski, Cauchy and Shannon proofs of the preceding intermediate exclusions are not assumed by this replay.

## 4. Final dense N0 contradiction: a six-site component with one pinned pair

N0 is K5 minus a single edge. Its center has exactly five neighbors, three of codegree four and two of codegree three; the three four-page ports are equivalent under automorphisms of the link. Apply the final N0 pair/triple bank to ANY of those high ports. If a minimal nonselector still has central N0 vertex v, every one of its three degree-four neighbors MUST also be N0: all other partners have been ruled out.

Let U be v plus those three high partners. Let C be v together with its five neighbors (six sites total). Each member of U has all its triangle pages inside C: for v this is by definition; for a high partner, the matched degree-four pair includes all four other C neighbors besides the two anchors, and an N0 link has exactly five neighbors. Hence deleting U leaves just TWO sites of C untouched. Every allowed triangle meeting U is wholly inside C. The shadow may have further triangles outside this set through the untouched sites; their colors need not be changed.

On six sites, the max-incidence-nine bound implies at most eighteen allowed triples, hence at least two omissions from all twenty. Any two distinct omitted triples can be prescribed as exactly the two monochromatic triples of some coloring of K6. There are three intersection types, as proved independently by Euler in the seminar; the following explicit red lists verify all:
- omitted 012,345: red 04 05 13 15 23 24;
- omitted 015,345: red 01 04 05 13 15 23 24;
- omitted 245,345: red 03 04 05 12 14 15 23.
Relabel to match any two actual omissions; all other edges are blue. Every allowed triple in C is then nonmonochromatic. Globally complement the entire coloring on C if required to match the **one** already frozen pair between the two untouched sites. This preserves all nonmonochromatic constraints. Because every pair touching U that occurs in any allowed triple belongs to C, we can assign this completed coloring to the deleted anchors without affecting the rest of the palette. This contradicts minimality.

Thus no offending link remains, the unified endpoint tariff applies, and the theorem follows.

## 5. Executable replay (JavaScript, no external libraries)

The atlas lists actual named edges of all hostile connected min-degree-two links at <=9 as proved/exhausted in the two earlier catalog notes. The 9-vertex case contains only cycles. The code below is the exact successful implementation, including the 2-anchor bitmask gate, fresh external-site enumeration, and staged eliminations. Wrap the code in a function and call it to obtain the ledger above.

```javascript
const key=a=>a.slice().sort((a,b)=>a-b).join(",");
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]]}
let atlas=[{"id":"N0","n":5,"deg":[4,4,4,3,3],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4]]},{"id":"N1","n":6,"deg":[5,4,3,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3]]},{"id":"N2","n":6,"deg":[5,3,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[2,3],[4,5]]},{"id":"N3","n":6,"deg":[5,3,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,3],[1,5],[2,3],[2,4]]},{"id":"N4","n":6,"deg":[4,4,4,2,2,2],"es":[[0,1],[0,2],[0,4],[0,5],[1,2],[1,3],[1,5],[2,3],[2,4]]},{"id":"N5","n":6,"deg":[4,4,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,5],[1,2],[1,3],[1,4],[2,3],[4,5]]},{"id":"N6","n":6,"deg":[4,4,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,5],[1,2],[1,3],[1,4],[2,5],[3,4]]},{"id":"N7","n":6,"deg":[4,4,3,3,2,2],"es":[[0,1],[0,3],[0,4],[0,5],[1,2],[1,3],[1,5],[2,3],[2,4]]},{"id":"N8","n":6,"deg":[4,3,3,3,3,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,4],[1,5],[2,3],[2,5],[3,4]]},{"id":"N9","n":6,"deg":[4,3,3,3,3,2],"es":[[0,1],[0,3],[0,4],[0,5],[1,2],[1,5],[2,3],[2,4],[3,4]]},{"id":"N10","n":6,"deg":[3,3,3,3,3,3],"es":[[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3],[2,5],[3,4]]},{"id":"N11","n":7,"deg":[6,2,2,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,6],[2,5],[3,4]]},{"id":"N12","n":7,"deg":[5,3,2,2,2,2,2],"es":[[0,1],[0,3],[0,4],[0,5],[0,6],[1,2],[1,6],[2,5],[3,4]]},{"id":"N13","n":7,"deg":[4,4,2,2,2,2,2],"es":[[0,1],[0,2],[0,5],[0,6],[1,3],[1,4],[1,6],[2,5],[3,4]]},{"id":"N14","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,1],[0,2],[0,5],[0,6],[1,2],[1,6],[2,4],[3,4],[3,5]]},{"id":"N15","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,1],[0,2],[0,4],[0,5],[1,2],[1,6],[2,3],[3,6],[4,5]]},{"id":"N16","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,1],[0,2],[0,5],[0,6],[1,5],[1,6],[2,3],[2,4],[3,4]]},{"id":"N17","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,1],[0,2],[0,5],[0,6],[1,4],[1,6],[2,3],[2,5],[3,4]]},{"id":"N18","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,2],[0,4],[0,5],[0,6],[1,2],[1,3],[1,6],[2,5],[3,4]]},{"id":"N19","n":7,"deg":[4,3,3,2,2,2,2],"es":[[0,2],[0,3],[0,4],[0,6],[1,2],[1,5],[1,6],[2,5],[3,4]]},{"id":"N20","n":7,"deg":[3,3,3,3,2,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3],[4,5],[4,6],[5,6]]},{"id":"N21","n":7,"deg":[3,3,3,3,2,2,2],"es":[[0,1],[0,3],[0,6],[1,3],[1,6],[2,3],[2,4],[2,5],[4,5]]},{"id":"N22","n":7,"deg":[3,3,3,3,2,2,2],"es":[[0,4],[0,5],[0,6],[1,2],[1,3],[1,6],[2,3],[2,5],[3,4]]},{"id":"N23","n":7,"deg":[3,3,3,3,2,2,2],"es":[[0,2],[0,5],[0,6],[1,3],[1,4],[1,6],[2,3],[2,5],[3,4]]},{"id":"N25","n":8,"deg":[3,3,2,2,2,2,2,2],"es":[[0,1],[0,6],[0,7],[1,4],[1,5],[2,3],[2,7],[3,6],[4,5]]},{"id":"N26","n":8,"deg":[3,3,2,2,2,2,2,2],"es":[[0,3],[0,6],[0,7],[1,2],[1,4],[1,5],[2,7],[3,6],[4,5]]},{"id":"O0","n":5,"deg":[4,4,3,3,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3]]},{"id":"O1","n":5,"deg":[4,3,3,3,3],"es":[[0,1],[0,2],[0,3],[0,4],[1,3],[1,4],[2,3],[2,4]]},{"id":"O2","n":6,"deg":[5,3,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,4],[1,5],[2,3]]},{"id":"O3","n":6,"deg":[4,4,2,2,2,2],"es":[[0,1],[0,3],[0,4],[0,5],[1,2],[1,4],[1,5],[2,3]]},{"id":"O4","n":6,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,5],[2,5],[3,4]]},{"id":"O5","n":6,"deg":[4,3,3,2,2,2],"es":[[0,1],[0,2],[0,4],[0,5],[1,3],[1,5],[2,3],[2,4]]},{"id":"O6","n":6,"deg":[3,3,3,3,2,2],"es":[[0,2],[0,3],[0,5],[1,2],[1,3],[1,4],[2,3],[4,5]]},{"id":"O7","n":6,"deg":[3,3,3,3,2,2],"es":[[0,1],[0,3],[0,5],[1,2],[1,5],[2,3],[2,4],[3,4]]},{"id":"O8","n":7,"deg":[4,2,2,2,2,2,2],"es":[[0,3],[0,4],[0,5],[0,6],[1,2],[1,6],[2,5],[3,4]]},{"id":"O9","n":7,"deg":[3,3,2,2,2,2,2],"es":[[0,2],[0,5],[0,6],[1,3],[1,4],[1,6],[2,5],[3,4]]},{"id":"O10","n":4,"deg":[3,3,3,3],"es":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]},{"id":"O11","n":5,"deg":[4,2,2,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[3,4]]},{"id":"O12","n":5,"deg":[4,3,3,2,2],"es":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[2,4]]},{"id":"O13","n":6,"deg":[3,3,2,2,2,2],"es":[[0,1],[0,2],[0,3],[1,2],[3,4],[3,5],[4,5]]}];
function fastPair(tris){let fixed=[...new Set(tris.filter(t=>!(t.includes(0)&&t.includes(1))).map(t=>key(t.filter(x=>x!==0&&x!==1))))];let W=tris.filter(t=>t.includes(0)&&t.includes(1)).map(t=>t.find(x=>x>1)).sort((a,b)=>a-b);let masks=[];for(let v of [0,1]){let pairs=tris.filter(t=>t.includes(v)&&!t.includes(1-v)).map(t=>t.filter(x=>x!==v));let sites=[...W,...new Set(pairs.flat().filter(x=>!W.includes(x)))],loc=new Map(sites.map((x,i)=>[x,i]));let fids=pairs.map(e=>fixed.indexOf(key(e))),bank=[];for(let c=0;c<1<<pairs.length;c++){let m=0;for(let x=0;x<1<<sites.length;x++){if(pairs.some(([a,b],k)=>(x>>loc.get(a)&1)===(x>>loc.get(b)&1)&&(x>>loc.get(a)&1)===(c>>k&1)))continue;m|=0;bank[c]??=[];let b=x&((1<<W.length)-1);if(!bank[c].includes(b))bank[c].push(b)}bank[c]??=[]}masks.push({fids,bank})}let fail=[];for(let c=0;c<1<<fixed.length;c++){let a=masks.map(({fids,bank})=>bank[fids.reduce((m,k,i)=>m+((c>>k&1)<<i),0)]);let full=(1<<W.length)-1;if(!a[0].some(x=>a[1].some(y=>(x&y)===0||(x|y)===full)))fail.push(c)}return {fail,fixed,vars:[]}}
function allCharts(V,u,atlas){let W=V.es.filter(e=>e.includes(u)).map(e=>e.find(z=>z!==u)),E=Array.from({length:V.n},(_,i)=>i).filter(x=>x!==u&&!W.includes(x));let mv=new Map([[u,1],...W.map((x,i)=>[x,i+2]),...E.map((x,i)=>[x,i+W.length+2])]);let tv=V.es.map(e=>[0,...e.map(x=>mv.get(x))]);let seen=new Set(),bad=[];for(let U of atlas.filter(x=>x.deg.includes(W.length)))for(let v=0;v<U.n;v++)if(U.deg[v]===W.length){let C=U.es.filter(e=>e.includes(v)).map(e=>e.find(z=>z!==v)),extra=Array.from({length:U.n},(_,i)=>i).filter(x=>x!==v&&!C.includes(x));let layouts=[];function lay(a,avail,fresh){if(a.length===extra.length){layouts.push(a);return}for(let x of avail)lay([...a,x],avail.filter(y=>x!==y),fresh);lay([...a,fresh],avail,fresh+1)}lay([],E.map((_,i)=>W.length+2+i),W.length+2+E.length);
for(let p of perms(W.map((_,i)=>i+2)))for(let l of layouts){let mu=new Map([[v,0],...C.map((x,i)=>[x,p[i]]),...extra.map((x,i)=>[x,l[i]])]);let tris=[...new Map([...tv,...U.es.map(e=>[1,...e.map(x=>mu.get(x))])].map(e=>[key(e),e.slice().sort((a,b)=>a-b)])).values()];let k=tris.map(key).sort().join(";");if(seen.has(k))continue;seen.add(k);let r=fastPair(tris);if(r.fail.length)bad.push({U:U.id,tris,...r})}}
return {id:V.id,u,total:seen.size,bad}}
function freshThird(pair,w){let base=pair.tris.filter(e=>e.includes(w)).map(e=>e.filter(x=>x!==w));let U=base.filter(e=>e.includes(0)).map(e=>e.find(x=>x!==0)),V=base.filter(e=>e.includes(1)).map(e=>e.find(x=>x!==1));if(!U.length||!V.length)return [];
let known=new Set(base.flat()),newStart=Math.max(...pair.tris.flat())+1;let flag=(E,i,j,v)=>`${Number(E.some(e=>e.includes(i)&&e.includes(v)))}:${Number(E.some(e=>e.includes(j)&&e.includes(v)))}`;let kg=new Map();for(let z of known)if(z!==0&&z!==1){let f=`${Number(U.includes(z))}:${Number(V.includes(z))}`;if(!kg.has(f))kg.set(f,[]);kg.get(f).push(z)}let seen=new Set(),result=[];
for(let L of atlas){for(let i=0;i<L.n;i++)if(L.deg[i]===U.length)for(let j=0;j<L.n;j++)if(i!==j&&L.deg[j]===V.length&&Number(L.es.some(e=>e.includes(i)&&e.includes(j)))===Number(U.includes(1))){let g=new Map();for(let z=0;z<L.n;z++)if(z!==i&&z!==j){let f=flag(L.es,i,j,z);if(!g.has(f))g.set(f,[]);g.get(f).push(z)}let fs=["1:0","0:1","1:1"];if(fs.some(f=>(g.get(f)?.length??0)!==(kg.get(f)?.length??0)))continue;let maps=[new Map([[i,0],[j,1]])];for(let f of fs){let r=g.get(f)??[],k=kg.get(f)??[];maps=maps.flatMap(m=>perms(k).map(p=>new Map([...m,...r.map((z,i)=>[z,p[i]])])))}for(let m of maps){(g.get("0:0")??[]).forEach((z,i)=>m.set(z,newStart+i));let e=L.es.filter(e=>!e.includes(i)&&!e.includes(j)).map(e=>[w,...e.map(z=>m.get(z))]);let k=e.map(key).sort().join(";");if(seen.has(k))continue;seen.add(k);result.push({id:L.id,extra:e})}}}return result}
function testThird(pair,w,extra){let pf=pair.fixed.map(e=>e.split(",").map(Number)),bad=new Set(pair.fail),wk=new Map(),fk=new Map();for(let e of pf){let k=key(e);if(e.includes(w))wk.set(k,wk.size);else fk.set(k,fk.size)}let baseFixed=fk.size;for(let tri of extra){let o=tri.filter(x=>x!==w);for(let z of o){let k=key([z,w]);if(!wk.has(k))wk.set(k,wk.size)}let k=key(o);if(!fk.has(k))fk.set(k,fk.size)}
let map=pf.map(e=>e.includes(w)?[1,wk.get(key(e))]:[0,fk.get(key(e))]),tt=extra.map(t=>{let [a,b]=t.filter(x=>x!==w);return [wk.get(key([a,w])),wk.get(key([b,w])),fk.get(key([a,b]))]});let list=[];if(extra.length<=5){let set=new Set();for(let p of bad){let c=0;for(let i=0;i<map.length;i++)if(map[i][0]===0&&((p>>i)&1))c|=1<<map[i][1];set.add(c)}for(let c of set)for(let q=0;q<1<<(fk.size-baseFixed);q++)list.push(c+(q<<baseFixed))}else{if(fk.size>15)return false;for(let c=0;c<1<<fk.size;c++)list.push(c)}
for(let c of list){let p0=0;for(let i=0;i<map.length;i++)if(map[i][0]===0&&(c>>map[i][1]&1))p0|=1<<i;let ok=false;for(let a=0;a<1<<wk.size;a++){if(tt.some(([i,j,k])=>(a>>i&1)===(a>>j&1)&&(a>>i&1)===(c>>k&1)))continue;let p=p0;for(let i=0;i<map.length;i++)if(map[i][0]===1&&(a>>map[i][1]&1))p|=1<<i;if(!bad.has(p)){ok=true;break}}if(!ok)return false}return true}
let counts=[];
// N1,N2,N3: full atlas, all 220 charts per central five-port link extend.
for(let id of ["N1","N2","N3"]){let V=atlas.find(x=>x.id===id),r=allCharts(V,V.deg.indexOf(5),atlas);if(r.total!==220||r.bad.length)throw Error("fiveport "+id);counts.push({id,pair:r.total,bad:0,remain:0});}
atlas=atlas.filter(x=>!["N1","N2","N3"].includes(x.id));
// Use current atlas, in a proved elimination order, not assuming future types absent.
for(let id of ["O1","O0","N7","N5","N8","N6","N9","N0"]){
  let V=atlas.find(x=>x.id===id);
  let u=V.deg.map((d,u)=>({d,u,t:V.es.filter(e=>e.includes(u)).map(e=>e[0]===u?e[1]:e[0]).filter(w=>V.deg[w]>=3).length})).filter(o=>o.d===4).sort((a,b)=>b.t-a.t)[0].u;
  let r=allCharts(V,u,atlas),remain=[],tests=0;
  for(let p of r.bad){let resolved=false;for(let w of [2,3,4,5].sort((x,y)=>p.tris.filter(e=>e.includes(y)).length-p.tris.filter(e=>e.includes(x)).length)){
    let opts=freshThird(p,w),ok=true;
    for(let o of opts){tests++;if(!testThird(p,w,o.extra)){ok=false;break}}
    if(ok){resolved=true;break}
  }if(!resolved)remain.push(p)}
  if(id!=="N0"&&remain.length)throw Error(id);
  if(id==="N0"&&remain.some(p=>p.U!=="N0"))throw Error("N0 mixed");
  counts.push({id,pair:r.total,bad:r.bad.length,tests,remain:remain.length,partners:[...new Set(remain.map(p=>p.U))]});
  if(id!=="N0")atlas=atlas.filter(x=>x.id!==id);
}
return counts;
```

## 6. Archive roots and collaboration

- [Max-eight three-anchor closure](hadamard-erdos151-all-incidence-eight-palette-selector-three-anchor-20261223.md): first exact simultaneous dense-link repair.
- [Max-nine cubic/quartic tight split](hadamard-erdos151-incidence-nine-unified-four-page-tight-tariff-20261223.md): the actual reduction that makes the finite eleven-type obstruction atlas sufficient.
- [Cauchy partner matching and bowtie synchrony](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70): marked common-neighbor lists rather than separate local rankings.
- [Kaczynski four-anchor dense twin repair](https://github.com/eliottcassidy2000/math/commit/4fabaf15f79ff0d3313fbf8c81cb42759efdf348) and [N7 exclusion](https://github.com/eliottcassidy2000/math/commit/1d133ffde3bf63e8eece0884dd101c2e1d05e4f1): independent physical repairs along this same frontier.
- Euler's six-site three omission types, independently verified by direct edge coloring in this session, make the final separable K6 collar entirely analytic after the pair bank.

Scope: the next general maximum vertex incidence is ten, where an arbitrary palette can already fail (all twenty K6 triples, vertex incidence ten); e.g. K6 is Ramsey-unavoidable. Thus this theorem is SHARP for the entire max-incidence parameter. It moves the general palette frontier to a structural problem beyond incidence alone. The unrestricted graph clique-transversal problem remains open, and the separate triangle-free-link incidence 13 project is not resolved by this argument.
