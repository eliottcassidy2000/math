# Integral plane drawings at the Kuratowski–Petersen repair boundary

Shiva Kintali's [December 2026 preprint](https://hexagonmath.org/pdf/2612.03660v1#page=1) claims that every finite simple planar graph admits a crossing-free straight-line drawing with integer coordinates and integer edge lengths. The method uses rational endpoints and rational lengths before clearing denominators. This note does not audit the preprint's general extension argument: it gives explicit small certificates and an exact repair census, and distinguishes that claim from the older [equal-unit-distance repairs](https://github.com/eliottcassidy2000/math/commit/5204d5d3d028404ae531f9964fcd2e51e1ca6c04).

## Sharp deletion amounts and the Petersen census

For K₅ and K₃,₃, one edge deletion is necessary and sufficient. Symmetry makes any edge equivalent; coordinates below prove the sufficient direction without the preprint. The [archive's common Petersen carrier](https://github.com/eliottcassidy2000/math/commit/73f96a2a39444cc8b5560a0a0e3d8ab6df1f94c4) displays both Kuratowski exits: contract a perfect matching to obtain K₅, or remove a vertex and suppress its degree-two neighbors to obtain K₃,₃. Thus deleting just one edge of Petersen is never enough: the graph still contains Petersen minus an endpoint of that edge. Here is the full two-edge census on labelled edges:

| deleted edges | count | suppressed core or obstruction | planar? |
|---|---:|---|---|
| share a Petersen vertex | 30 | contains Petersen minus that vertex | no |
| disjoint, use the same four of the five labels | 15 | K₃,₃ subdivision | no |
| disjoint, use different four-label supports | 60 | triangular prism subdivision | yes |

Label vertices of Petersen by two-subsets of {0,1,2,3,4}, and join disjoint subsets. Each Petersen edge pairs up four labels. There are 10·choose(3,2)=30 incident pairs, and 5·choose(3,2)=15 pairs with identical four-label support; the latter are automatically disjoint. Out of choose(15,2)=105 pairs, 60 remain. The identical-support case is one S₅ orbit, because permuting four labels acts as S₃ on their three pairings. For distinct supports, each matching is specified by the label in their common triple that is paired to its own exclusive label; equal choices make the two Petersen edges incident, and unequal choices form one orbit under permutations of the common triple. So a single labelled representative suffices in each row.

For identical support, delete (01,23) and (02,13). The suppressed core has sides {03,04,34} and {12,14,24}; the four nontrivial branch paths are 04–13–24, 04–23–14, 14–02–34 and 24–01–34. For different support delete (01,23) and (02,14). The core triangles are (03,04,12) and (24,13,34) with matching in that order. The only stretched edges are 03–14–23–04, 13–02–34 and 24–01–34. Since the same-support repairs remain nonplanar, the marked pair of deletions matters even when the count and the degrees agree.

## Coordinate certificates

Every row lists vertices at integer coordinates. For K₅ and K₃,₃ take all template edges except the declared missing one. For Petersen use disjoint-pair edges except the two above.

- **K₅ minus ae.** a=(3575,0), b=(−1001,3432), c=(−1001,−3432), d=(0,0), e=(−425,0). The outer face is abc, d lies inside it and e lies strictly inside dbc. These are two nested tripod insertions. The three outer sides have lengths 5720,5720,6864; d has lengths 3575 to the outer vertices; the extra lengths are 425,3480,3480. The deleted segment ae is not reinstatable in this embedding: its interior would contain d.
- **K₃,₃ minus a₀b₀.** a₀=(−14,0), a₁=(0,0), a₂=(50,0), b₀=(25,0), b₁=(−14,48), b₂=(−14,−48). Suppress a₀ and b₀ to get an integral K₄ with outer face a₂b₁b₂ and interior vertex a₁. The two subdivisions are integer midpoints, on edges of lengths 96 and 50.
- **Petersen minus the different-support pair.** 03=(−14,48), 04=(−14,−48), 12=(50,0), 24=(−7,24), 13=(−7,−24), 34=(25,0), 14=(−14,16), 23=(−14,−16), 02=(9,−12), 01=(9,12). The inner prism triangle is a half-scale copy about the origin of the outer one. The subdivided sides are trisected at length 32 or bisected at length 20. The three spokes have length 25. The occupied integer box is only 64 by 96; optimality of the box is not asserted.

The number of edges repaired is a topological invariant of the deletion problem, but the unit constraint is different. In the prior archive, K₅ and K₃,₃ each top out at seven unit template edges among distinct planar points, before even requiring a plane straight-line drawing. Here the integral plane drawings retain nine and eight, respectively. This also separates the [archived integer-flow metric](https://github.com/eliottcassidy2000/math/commit/e2d995a66342d88d6bd15a1e2916586cd614891a) from drawing lengths: its contraction deletes an energy term, whereas the drawing subdivisions above split a straight paid segment into lengths that add.

## Exact replay

The verification checks integer edge lengths, distinct vertices, absence of vertices on nonincident edges, and segment crossings. The census additionally computes degree-two suppression on all 105 deletion pairs. The orbit proof above identifies the incident case even without recognizing its suppressed core.

~~~js
const K5=Array.from({length:5},(_,i)=>i).flatMap(i=>Array.from({length:5-i-1},(_,j)=>[i,i+j+1]));
const P=K5.flatMap((a,i)=>K5.flatMap((b,j)=>i<j&&a.every(x=>!b.includes(x))?[[i,j]]:[]));
function core(E) {
 const A=Array.from({length:10},()=>[]);
 E.forEach(([i,j])=>{A[i].push(j);A[j].push(i);});
 for(let i=0;i<A.length;i++) if(A[i].length===2){
  const [a,b]=A[i];A[a].splice(A[a].indexOf(i),1,b);A[b].splice(A[b].indexOf(i),1,a);A[i]=[];
 }
 const X=A.filter(x=>x.length);
 const simple=X.every(x=>new Set(x).size===x.length);
 const triangles=A.reduce((s,a)=>s+a.reduce((t,j)=>t+A[j].filter(k=>a.includes(k)).length,0),0)/6;
 return [X.length,simple,triangles];
}
let stat={},examples={};
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
 const c=core(P.filter((_,k)=>k!==i&&k!==j));
 stat[c]=(stat[c]??0)+1;examples[c]??=[P[i].map(v=>K5[v]),P[j].map(v=>K5[v])];
}
console.log({stat,examples});
function certify(V,E){
 const key=Object.keys(V), det=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
 const on=(a,b,c)=>det(a,b,c)===0&&c.every((x,i)=>x>=Math.min(a[i],b[i])&&x<=Math.max(a[i],b[i]));
 if(new Set(Object.values(V).map(String)).size!==key.length)throw "coincident";
 const d=[];
 E.forEach(([x,y],i)=>{
  const a=V[x],b=V[y],s=(a[0]-b[0])**2+(a[1]-b[1])**2,l=Math.sqrt(s);
  if(l%1||key.some(z=>z!==x&&z!==y&&on(a,b,V[z])))throw ["edge",x,y];
  d.push(l);
  for(const [z,w] of E.slice(0,i)){
   if([z,w].includes(x)||[z,w].includes(y))continue;
   const c=V[z],f=V[w];
   if(det(a,b,c)*det(a,b,f)<0&&det(c,f,a)*det(c,f,b)<0)throw ["cross",x,y,z,w];
  }
 });
 return d.sort((a,b)=>a-b);
}
const v5={a:[3575,0],b:[-1001,3432],c:[-1001,-3432],d:[0,0],e:[-425,0]};
const e5=Object.keys(v5).flatMap((x,i)=>Object.keys(v5).slice(i+1).filter(y=>x+y!=="ae").map(y=>[x,y]));
const v33={a0:[-14,0],a1:[0,0],a2:[50,0],b0:[25,0],b1:[-14,48],b2:[-14,-48]};
const e33=[0,1,2].flatMap(x=>[0,1,2].filter(y=>x||y).map(y=>["a"+x,"b"+y]));
const vP={"03":[-14,48],"04":[-14,-48],"12":[50,0],"24":[-7,24],"13":[-7,-24],"34":[25,0],"14":[-14,16],"23":[-14,-16],"02":[9,-12],"01":[9,12]};
const eP=P.map(([i,j])=>[K5[i].join(""),K5[j].join("")]).filter(e=>!["01,23","02,14"].includes(e.join()));
console.log(certify(v5,e5),certify(v33,e33),certify(vP,eP));
~~~
