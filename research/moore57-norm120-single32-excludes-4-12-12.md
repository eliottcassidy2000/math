# The 4+12+12 class signature is impossible in the single-32 norm-120 chart

This removes the exceptional split-cover row of [Euler's six component signatures](https://github.com/eliottcassidy2000/math/blob/ecfc53da4fffe093714765493e2545086c7070e1/research/moore57-norm120-single32-class-component-signatures.md). The obstruction is a signed two-cover test: the size-24 cover of a size-12 block must respect a *prescribed pair of tetrahedral colors in each fiber*. Unmarked cover existence by itself does not fail.

Use the [transversal packet notation](https://github.com/eliottcassidy2000/math/blob/f6c61f48e9f5314fa7088ea11d74569af0679318/research/moore57-norm120-single-32-transversal-equivalence.md). Write T for the tetrahedron of class vertices, C for the 32-letter component, and D,E for the two 12-class components. The word components are X of size eight and Y,Z of size 24. The component quotient (up to exchanging sizes 12 and 24) has row sums:
```
             T  D  E  C
letter K4    0  0  0  8
X            1  3  0  4
Y            1  1  2  4
Z            0  2  2  4
```
For clarity: T meets X and one of the size-24 components Y. The X row's remaining three contacts go into one size-12 component D by divisibility; its inner product with the Y row forces that row to have 1 into D. The other entries then follow from row sums and norms. The entries are row degrees, not block sizes.

## The first rectangular block determines the graph on D

Both X and Y cover the tetrahedron T by their single class neighbor in T. Thus X is a connected two-lift of K₄, with two words of every T-color. A vertex of D has two neighbors in X and the pair cannot be an X-deficiency edge or lie in a common color fiber (the latter pair already shares its class in T). Different D vertices give different pairs. Each X vertex has exactly three allowed partners (exclude its three deficiency neighbors and its one same-color mate); it has exactly three D contacts. Hence D labels **all 12 edges of H**, the complementary cross-fiber two-lift on X obtained by toggling all six voltages. Its X incidence block N is the vertex-edge incidence of H.

Let A_X and A_D be their cubic deficiency adjacencies. The common support intertwiner imposes A_X N = N A_D. Also adjacent vertices of D cannot label H edges that share a vertex, since those classes would already intersect at this X word. The replay enumerates every possible triple of neighbors for a D vertex by comparing the endpoint multiset of three H edges with the multiset of X-neighbors of that vertex's two endpoints. Enforce symmetry across all rows. Among the 56 connected two-lift presentations of X, the 48 triangle-containing presentations admit none. The eight cube presentations admit two D graphs each, all connected and cubic.

## The second block is a pinned two-lift, and none exists

The Y×D block has row sum 1 and column sum 2, and intertwines the two cubic deficiency adjacencies. Therefore mapping the Y vertex to its unique D contact is a graph cover: the three neighbors project bijectively to the three neighbors of its image. Hence Y must be a connected two-lift of the corresponding D graph.

A D vertex has exactly one common neighbor with each of the four T vertices, because D and T are different deficiency components. Its two X contacts already realize two distinct T-colors (the endpoints of the complementary cross-fiber H edge). So **the two Y sheet vertices above this D vertex must realize precisely the other two T-colors**. At the same time the T-coloring on Y is itself a cover, hence a proper four-coloring of the square of Y. This pins a two-element domain on each Y fiber and forbids equal colors within that fiber.

A spanning-tree gauge leaves seven binary voltages on a cubic order-12 D, so there are 127 connected two-lifts per D presentation. The replay checks all **2,032** of these over the 16 presentations and finds no proper square coloring respecting the pinned pairs. It does not identify isomorphic D presentations or assume independently realizable colors on disjoint pieces. Consequently the case 4+12+12 is impossible. The other five class signatures and the overall Moore graph are not decided.

```js
function canon(a){return [...a].sort((x,y)=>x-y).join(",")}
function paired(mask){
 const A=Array.from({length:8},()=>[]),H=[];
 let j=0;
 for(let x=0;x<4;x++)for(let y=x+1;y<4;y++,j++)for(let s=0;s<2;s++){
  const u=2*x+s,v=2*y+(s^(mask>>j&1));A[u].push(v);A[v].push(u);H.push([u,v^1]);
 }
 const countTri=A.reduce((t,ns,u)=>t+ns.reduce((s,v)=>s+A[v].filter(w=>ns.includes(w)).length,0),0)/6;
 const D=H.map(([u,v],i)=>{
  const target=canon([...A[u],...A[v]]), pot=H.map((p,j)=>p.every(x=>x!==u&&x!==v)?j:-1).filter(x=>x>=0),L=[];
  for(let a=0;a<pot.length;a++)for(let b=a+1;b<pot.length;b++)for(let c=b+1;c<pot.length;c++){
   const e=[pot[a],pot[b],pot[c]];
   if(canon(e.flatMap(j=>H[j]))===target)L.push(e.reduce((s,j)=>s|(1<<j),0));
  }
  return L;
 });
 let count=0,samples=[];
 function search(D){
  while(true){
   let stable=true;
   for(let i=0;i<12;i++){
    // Use individual bits, not shifted suffixes.
    const E=D[i].filter(row=>D.every((d,j)=>j===i||d.some(r=>((row>>j)&1)===((r>>i)&1))));
    if(E.length===0)return;
    if(E.length!==D[i].length){D[i]=E;stable=false;}
   }
   if(stable)break;
  }
  let i=D.findIndex(d=>d.length>1);if(i<0){count++;samples.push(D.map(d=>d[0]));return;}
  for(const row of D[i])search(D.map((d,j)=>j===i?[row]:d.slice()));
 }
 search(D.map(d=>d.slice()));
 return {mask,countTri,H,options:D.map(d=>d.length),count,samples};
}

function liftsOfB12(S,base){
 const G=S.map(s=>Array.from({length:12},(_,j)=>j).filter(j=>s>>j&1)),E=G.flatMap((r,i)=>r.filter(j=>j>i).map(j=>[i,j]));
 let tree=new Set(),vis=new Set([0]);for(const i of vis)for(const j of G[i])if(!vis.has(j)){vis.add(j);tree.add(Math.min(i,j)+","+Math.max(i,j));}
 const masks=1<<(E.length-tree.size); let cnt=0, colLift=[];
 for(let mask=0;mask<masks;mask++){
  let k=0,A=Array.from({length:24},()=>[]);
  for(const [x,y]of E){let s=tree.has(x+","+y)?0:(mask>>k++&1);
   for(let t=0;t<2;t++){const u=2*x+t,v=2*y+(t^s);A[u].push(v);A[v].push(u);}
  }
  let vis2=new Set([0]);for(let i of vis2)for(let j of A[i])vis2.add(j);if(vis2.size!==24)continue;cnt++;
  const H=A.map((w,i)=>[...new Set([...w,...w.flatMap(j=>A[j])])].filter(x=>x!==i));
  let opt=Array.from({length:24},(_,i)=>15^((1<<(base[i>>1][0]>>1))|(1<<(base[i>>1][1]>>1)))),c=Array(24).fill(-1); for(let i=0;i<24;i++)H[i].push(i^1);
  function set(i,k){c[i]=k;let L=[];for(let j of H[i])if(opt[j]&(1<<k)){L.push(j);opt[j]^=1<<k;}return L;}
  function pop(x){return (x&1)+(x>>1&1)+(x>>2&1)+(x>>3&1)}
  function go(){
   let v=-1,d=5;for(let j=0;j<24;j++)if(c[j]<0&&pop(opt[j])<d){v=j;d=pop(opt[j]);}
   if(v<0)return c.slice();
   const z=opt[v];for(let k=0;k<4;k++)if(z>>k&1){
    const L=set(v,k),r=go();if(r)return r;c[v]=-1;for(let j of L)opt[j]^=1<<k;
   }return null;
  }
  const h=go();
  if(h)colLift.push([mask,h]);
 }
 return {cnt,colLift};
}

let connected=0, cube=0, triangular=0, b12=0, good=0, liftCount=0;
for(let mask=0;mask<64;mask++){
 const P=paired(mask);
 if(P.countTri===8)continue; // trivial lift: both copies of K4.
 connected++;
 if(P.countTri===4){triangular++;if(P.samples.length)throw Error("triangle branch");continue;}
 if(P.countTri!==0||P.samples.length!==2)throw Error("cube branch");
 cube++;b12+=P.samples.length;
 for(const S of P.samples){
  const q=liftsOfB12(S,P.H);liftCount+=q.cnt;good+=q.colLift.length;
 }
}
if([connected,triangular,cube,b12,liftCount,good].join()!=="56,48,8,16,2032,0")throw Error("replay");
```

**Archive transfers.** The [two-port tree-page read rules](https://github.com/eliottcassidy2000/math/commit/d8c62098d282442c0ae1cbbdb4b058107c17c008) distinguish a feasible local path arrangement from its joint constraints at shared ports; here the four T-colors are common ports for both rectangular blocks. The [narrow Collatz lane classifier](https://github.com/eliottcassidy2000/math/commit/083f46b684c973ca8237e39eed80b62f9ab028ec) keeps the actual class label before locating a full board, like the pinned complementary pair in each lift fiber. The [March coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511) requires one genuinely joint test above the marginal counts; here it is the same-color prohibition between the two lifted vertices in addition to the square-graph constraints.
