# Exact signless edge-read fault budgets on the first 42 square-sum vertices

Companion to the [first-42 atlas](https://github.com/eliottcassidy2000/numerology/commit/f1807932e013b7d6d1ee4bec8b1038fa6d1469e3). The square-sum graph fixes the physical edge names, while the additive readout uses either zero or an explicit set of known vertex marks.

Build the 71-edge graph on 1–42, joining i,j when i+j is a square. Put arbitrary unknown additive marks x_i on these named ports. Every sampled physical edge reports x_i+x_j once. The square condition selects the edges; it does not constrain the unknown marks. This is a linear report model, not a constraint that the reported sums are squares.

| Goal | Exact minimum |
|---|---:|
| No given marks, clean reads, over Q or any group with no nonzero 2-torsion | 42 edges |
| No given marks, survive one erased edge, same coefficients | 43 edges |
| One known mark, survive one erased edge over Z/2^k | 42 edges |
| One fixed bank must survive one erasure in both modes: no known mark over Q and one known mark over Z/2^k | 44 edges |
| Correct one arbitrary wrong edge over every additive coefficient group | At least five known vertex marks; with exactly those five, 59 edges |

Without any known mark, dyadic reports are ambiguous even with all edges: add the same element of order two to every mark. The one-error impossibility without known marks holds even over the rationals.

**Decoding rule.** Two candidate assignments agreeing on some reports differ by alternating signs along every retained edge. A connected component with a given mark forces the difference to zero in any coefficient group. With no given mark, a bipartite component keeps a free parameter; a nonbipartite component keeps precisely the 2-torsion. So check these conditions after every single edge deletion for one erasure, or every two deletions for one wrong report. The distinction is a signless-incidence counterpart to the seminar's oriented torus winding read, not an identification with it. For background see [Zaslavsky's signed graphs paper](https://doi.org/10.1016/0166-218X(82)90033-6).

**Witnesses and optimality through one erasure.** In the absence of 2-torsion, a clean bank needs at least one odd cycle per component, hence 42 edges. For one erasure it needs at least one extra edge per component; deleting a cycle edge from a unicycle would leave a bipartite component. The 43-edge witness is the successive-edge path below with extra edges 18–31 and 33–16. These close disjoint odd cycles of lengths 35 and 7; the only connecting edge is 31–33. Delete it and each side still decodes; delete a cycle edge and the whole network is still connected to the other odd cycle.
```
18 7 2 14 22 42 39 10 6 19 30 34 15 21 28 36 13 12 37 27 9 40 24 25 11 38 26 23 41 8 17 32 4 5 31 33 3 1 35 29 20 16
```
For the dyadic mode, one anchor means the bank must stay connected. The following circular list is a Hamiltonian cycle (include 31–18). Count degree to see that it is optimal at 42. Add the distinct chords 1–15 and 1–24 to reach the joint optimum 44. Each chord joins like parity along the rim, hence makes an odd cycle with either rim route. After any one deletion there is a connected spanning rim or rim path plus at least one surviving chord. For the clean odd-mode witness, keep the rim path and just one of those chords.
```
18 7 2 14 11 38 26 10 6 3 33 16 9 40 24 25 39 42 22 27 37 12 4 32 17 19 30 34 15 21 28 36 13 23 41 8 1 35 29 20 5 31
```
A hypothetical joint bank with 43 edges is connected, bridgeless, and bicyclic. Suppressing degree-two vertices leaves either a theta or two cycles meeting at one vertex. A theta has an even cycle, and deleting a suitable edge off it leaves that cycle as the sole cycle. Two odd cycles meeting in one vertex would use an odd number of vertices, not 42; if either is even, delete an edge of the other. Thus both shapes fail the odd-mode test. The 43-edge witness's bridge is legal in the unanchored odd-mode test and fatal in the singly anchored dyadic test.

**One wrong report.** The five vertices 18, 32, 36, 37, 38 have degree two in the full graph. An unknown mark at any of them can change just two reports, so all five must be given. The other 37 vertices must have sampled degree at least three. The five edges from the given marks to vertices of full degree three are obligatory: 17–32, 18–31, 26–38, 27–37, 28–36. This requires at least (37×3+5)/2=58 edges. Equality forces all unknowns to degree three and all five optional edges touching given marks to be absent. Now vertex 5 must drop one of its four edges, but neighbors 4 and 11 have just three remaining edges after 4–32 and 11–38 are dropped, and neighbors 20 and 31 already had degree three. Hence 58 is impossible.

For a 59-edge bank, omit exactly these 12 edges:
```
1–3  1–8  2–23  3–6  4–5  7–9  7–18  10–15  11–38  12–24  13–36  14–22
```
After any two more deletions every vertex still has a path to one of the five given marks; equivalently, merge the five given vertices and test connectivity. This proves distance at least three over every group and exactly three by the remaining degree-three ports. The replay checks all pairs of missing edges. There are 26 banks of 59 edges satisfying the individual degree constraints, and all 26 pass the same rooted connectivity test. Reproduce the 26 by listing deletable edges (both endpoints either anchored or originally above degree three), taking every 12-edge subset, and capping deletions at deg(v)−3 on each unanchored vertex; then run the two-edge BFS test from the entire anchor set. This count is labeled, not up to symmetry. To decode, try deleting each possible faulty report in turn, propagate from the anchors on the remaining edges, and discard inconsistent assignments. Every successful trial gives the same original marks.


## Executable replay

```js

const E=[];for(let i=1;i<=42;i++)for(let j=i+1;j<=42;j++)if(Number.isInteger(Math.sqrt(i+j)))E.push([i,j]);
const deg=Array(43).fill(0);for(const [i,j] of E){deg[i]++;deg[j]++;}
const A=[18,32,36,37,38],is=new Set(A);
const key=(i,j)=>[Math.min(i,j),Math.max(i,j)].join(",");
const eid=new Map(E.map(([i,j],k)=>[key(i,j),k]));
const path=P=>P.slice(1).map((v,i)=>eid.get(key(P[i],v)));
const p=[18,7,2,14,22,42,39,10,6,19,30,34,15,21,28,36,13,12,37,27,9,40,24,25,11,38,26,23,41,8,17,32,4,5,31,33,3,1,35,29,20,16],h=[18,7,2,14,11,38,26,10,6,3,33,16,9,40,24,25,39,42,22,27,37,12,4,32,17,19,30,34,15,21,28,36,13,23,41,8,1,35,29,20,5,31];
const rational=path(p).concat(eid.get("18,31"),eid.get("16,33"));
const ring=path(h.concat(h[0])),joint=ring.concat(eid.get("1,15"),eid.get("1,24"));
function decode(S,marked,bipAllowed){
 const G=Array.from({length:43},()=>[]);
 for(const e of S){if(!E[e])throw Error("bad edge");const [i,j]=E[e];G[i].push(j);G[j].push(i);}
 const M=new Set(marked),col=Array(43).fill(-1);
 for(let j=1;j<=42;j++)if(col[j]<0){
  let anchored=M.has(j),odd=false,Q=[j];col[j]=0;
  for(const v of Q)for(const z of G[v])if(col[z]<0){col[z]=1-col[v];Q.push(z);if(M.has(z))anchored=true;}else if(col[z]===col[v])odd=true;
  if(!anchored&&(!odd||bipAllowed))return false;
 }
 return true;
}
const eraseOne=(S,M,b)=>S.every((_,i)=>decode(S.filter((_,j)=>j!==i),M,b));
if(E.length!==71||new Set(p).size!==42||new Set(h).size!==42||rational.length!==43||
 !eraseOne(rational,[],false)||!eraseOne(joint,[],false)||!eraseOne(ring,[1],true)||!eraseOne(joint,[1],true))throw Error("single erasure");
let good=0,all=0;
const dd=deg.map((d,i)=>is.has(i)?d:d-3);
const cand=E.map(([i,j],k)=>dd[i]>0&&dd[j]>0?k:-1).filter(k=>k>=0);
const omitted=new Set();
function find(k,t){
 if(t===0){
  ++all;const B=E.map((_,i)=>i).filter(i=>!omitted.has(i));
  for(let x=0;x<B.length;x++)for(let y=x+1;y<B.length;y++)if(!decode(B.filter((_,i)=>i!==x&&i!==y),A,true))return;
  ++good;return;
 }
 for(let j=k;j<=cand.length-t;j++){
  const e=cand[j], [x,y]=E[e];
  if(dd[x]===0||dd[y]===0)continue;
  dd[x]--;dd[y]--;omitted.add(e);find(j+1,t-1);omitted.delete(e);dd[x]++;dd[y]++;
 }
}
find(0,12);
if(all!==26||good!==26)throw Error("one error census");

```
