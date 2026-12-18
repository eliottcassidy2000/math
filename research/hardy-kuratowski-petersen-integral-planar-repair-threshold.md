# Integral drawings at the two Kuratowski exits from Petersen

[Kintali's preprint](https://hexagonmath.org/pdf/2612.03660v1) claims a straight-line integral drawing for every simple *planar* graph; its argument works with paid rational distances, a movable pentagonal boundary and disk extension before clearing denominators. The three marked nonplanar graphs here are not instances of that theorem. They are exact controls on the planarity hypothesis. The finite coordinate certificates below are independent of the preprint's general proof.

The [archived Petersen flow calculation](https://github.com/eliottcassidy2000/math/commit/e2d995a66342d88d6bd15a1e2916586cd614891a) gives two different operations: contracting the five spokes yields K5; deleting any vertex yields a K3,3 with a perfect matching subdivided. The [unit-circle archive](https://github.com/eliottcassidy2000/math/blob/9b56e266c7cfa4a5e989471fb10c5a12c0973a48/01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md) is a third setting, which does not test planarity in the Euclidean plane. In the following table a repair means **deleting edges**, not contracting them or merely redrawing with crossings.

| Original graph | Minimum deleted edges | Minimum repair locations |
|---|---:|---|
| K5 | 1 | Every edge |
| K3,3 | 1 | Every edge |
| Petersen | 2 | Exactly the 60 pairs that are disjoint and have an edge joining their endpoints |

For Petersen, one deleted edge never works: delete one endpoint to expose the archived subdivided K3,3 as a subgraph of the remaining graph. The same subgraph survives any pair of deleted edges sharing an endpoint. Of the remaining pairs, 15 are induced matchings (no connector), and 60 have exactly one connector. The Kneser model makes the three types explicit. For an induced matching, suppressing the four degree-two vertices gives K3,3, with four of its nine edges subdivided once. For the 60 successful pairs the suppressed graph is a triangular prism, with six unscaled graph-path lengths 1, two of length 2 and one of length 3. These lengths are **numbers of original edges**, not Euclidean distances; they are the weights that enter the older squared-current formula. The rotation replay checks all 105 edge pairs: the successful ones have two oriented spherical rotations each, the other 45 have none. Each deleted-edge graph is connected (the edge connectivity of the Petersen graph is three, or this can be checked directly).

## Integer-coordinate repairs

- **K5 minus one edge.** Take A=(−60,0), B=(60,0), and C,D,E=(0,25),(0,11),(0,32). Draw all edges except DE. A,B,E bound the outside; C is inside that triangle and D is inside ABC. The three distances from either A or B to C,D,E are 65,61,68. The vertical distances retained are 14 and 7.
- **K3,3 minus one edge.** Remove E from that drawing and subdivide the opposite K4 edges AB and CD at their midpoints. The missing edge of K3,3 would join those two new vertices.
- **Petersen minus the representative pair.** Draw a triangular prism with corresponding vertices at radii 100 and 50 on three rays: the outer vertices are (100,0),(−28,96),(−28,−96); the inner ones are their halves. Rational chord ratios and radial spokes give integer lengths. Multiply by six and divide the marked edges into two or three equal parts as required. This gives the exact retained Petersen graph, not just the suppressed prism.

A paid subdivision path may bend; a paid contracted edge need not survive contraction as a Euclidean segment. The preprint's drawing theorem does not by itself enforce the extra collinearities needed to rejoin straight edges after snapping a crossing, nor does the old flow norm do that. The finite bridge is instead that the *same labeled surgery* can be checked combinatorially, priced by the graph-path weights, and drawn with paid straight edges on the planar side.

## Exact replay (Node.js)

In Kneser order the vertices are the lexicographically ordered two-subsets of {0,…,4}. The connected deleted-edge graphs have 10 vertices and 13 edges, so the spherical rotation count asks for five faces. At a degree-three vertex both rotations are tried; all lower degrees have only one. The three coordinate certificates verify lengths, vertex-on-edge exclusion, and crossing absence.

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const P=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))P.push([i,j]);
function check(E,n=10){
 const A=Array.from({length:n},()=>[]);E.forEach(([x,y],i)=>{A[x].push(2*i);A[y].push(2*i+1);});
 const D=A.filter(a=>a.length===3);let sphere=0,max=0;
 for(let mask=0;mask<1<<D.length;mask++){
  const next=new Int16Array(E.length*2);let j=0;
  for(const a of A)if(a.length){const off=a.length===3&&(mask>>j++&1)?2:1;for(let k=0;k<a.length;k++)next[a[k]]=a[(k+off)%a.length];}
  const seen=new Uint8Array(next.length);let f=0;
  for(let i=0;i<next.length;i++)if(!seen[i]){f++;for(let k=i;!seen[k];k=next[k^1])seen[k]=1;}
  max=Math.max(max,f);if(f===2-n+E.length)sphere++;
 }return {sphere,max};
}
const c={};let good;
for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
 const a=P[i],b=P[j],connect=a.some(v=>b.includes(v))?0:P.some(e=>a.some(v=>e.includes(v))&&b.some(v=>e.includes(v)))?1:2;
 const result=check(P.filter((_,k)=>k!==i&&k!==j));
 const key=[connect,result.sphere,result.max].join();
 c[key]=(c[key]??0)+1;if(result.sphere&&!good)good=[a,b];
}
if(JSON.stringify(c)!==JSON.stringify({"0,0,3":30,"2,0,3":15,"1,2,5":60}))throw Error("deletion census");
function drawing(X,E){
 const ct=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
 const on=(a,b,c)=>ct(a,b,c)===0&&a.every((v,i)=>Math.min(v,b[i])<=c[i]&&c[i]<=Math.max(v,b[i]));
 if(new Set(X.map(p=>p.join())).size!==X.length||X.flat().some(x=>!Number.isInteger(x)))throw Error("coordinates");
 for(const [i,j] of E){
  const a=X[i],b=X[j],q=a.reduce((s,x,k)=>s+(x-b[k])**2,0);
  if(!Number.isInteger(Math.sqrt(q)))throw Error("length");
  for(let k=0;k<X.length;k++)if(k!==i&&k!==j&&on(a,b,X[k]))throw Error("vertex on edge");
 }
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
  const u=E[i],v=E[j];if(u.some(t=>v.includes(t)))continue;
  const [a,b]=u.map(t=>X[t]),[c,d]=v.map(t=>X[t]);
  if(ct(a,b,c)*ct(a,b,d)<0&&ct(c,d,a)*ct(c,d,b)<0)throw Error("crossing");
 }
}
const A=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
drawing([[-60,0],[60,0],[0,25],[0,11],[0,32]],A.concat([[0,4],[1,4],[2,4]]));
drawing([[-60,0],[60,0],[0,25],[0,11],[0,0],[0,18]],A.filter(([i,j])=>i+j!==1&&i+j!==5).concat([[0,4],[1,4],[2,5],[3,5]]));
const X=Array(10);for(const [i,p] of [[2,[100,0]],[3,[-28,96]],[4,[-28,-96]],[8,[50,0]],[5,[-14,48]],[9,[-14,-48]]])X[i]=p.map(v=>6*v);
const lerp=(i,j,a,b)=>X[i].map((x,k)=>((b-a)*x+a*X[j][k])/b);
X[6]=lerp(2,3,1,3);X[7]=lerp(2,3,2,3);X[1]=lerp(5,9,1,2);X[0]=lerp(8,9,1,2);
drawing(X,P.filter(([i,j])=>!(i===0&&j===7)&&!(i===1&&j===6)));
console.log({c,explicitDrawings:3});

```
