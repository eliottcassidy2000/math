# Erdős #151: the low-codegree triangle dual has an exact cut test

**PROVED for the stated certificate slice; #151 remains open.** The question on [Conjectures.io](https://conjectures.io/problems/erdos151-erdos-151) asks for a vertex transversal of the nontrivial maximal cliques of size at most n−H(n). This note addresses K₄-free graphs and the sufficient route of finding a triangle-free spanning red subgraph hitting those cliques. It gives an exact answer when every edge in three or more triangles is frozen blue.

## Build the dual and read its only obstruction

For each triangle of the original graph G make a vertex of a graph D. An edge of G in **exactly two** triangles joins their two vertices in D. Mark a D vertex **private** if its triangle contains an edge in exactly one triangle. Let U be the unmarked vertices, i.e. triangles without a private edge. Distinct triangles share at most one edge, so D is simple and has maximum degree at most three.

The following are equivalent:

1. A triangle-free red subgraph hits every nontrivial maximal clique of G, without using any edge in three or more triangles.
2. D has an edge subset of maximum degree two that covers U.
3. For every S⊆V(D), at most 2|S| vertices of U are isolated in D−S.
4. A bipartite matching can assign every u∈U a neighbor of D, with at most two assignments to any vertex.

**Translation.** The isolated maximal edges (edges of G in no triangle) are red automatically. K₄-freeness makes every triangle maximal and there are no larger maximal cliques. Each triangle must have one or two red edges. A shared usable red edge selects the corresponding dual edge. An uncovered private triangle can choose one of its private edges; a covered private triangle does not need one. This is exactly 1⇔2. For 2⇒3, each surviving isolated mandatory vertex consumes one slot in S, each of which has capacity two.

**Matching.** For 3⇒4, take X⊆U on the left of the two-copy bipartite matching graph. Write X₀ for the vertices having no neighbor inside X, and X₁=X∖X₀. With S=N_D(X₀), we have X₀∩S=∅, so |X₀|≤2|N_D(X₀)|. Also X₁⊆N_D(X)∩X, disjoint from N_D(X₀). Thus |X|≤2|N_D(X)| and Hall with two copies of each right vertex gives the assignment. Conversely a set of isolated mandatory vertices in D−S can only assign to S.

**Rounding the assignment.** Direct arcs from each u∈U to its assigned neighbor. Each vertex has indegree at most two, each mandatory vertex has outdegree one, and a private vertex has outdegree zero. Each weak component consists of a directed cycle or a private sink with trees attached and directed toward it. In any hanging tree, take a deepest vertex having children, off the cycle and not the sink. Its one or two children are leaves. Keep the corresponding K₂ or P₃ and remove those vertices; no remaining arc points at a removed vertex. Iterate. At a sink, keep the star with its at most two remaining leaves, or nothing at an isolated private sink. On a cycle each vertex has at most one remaining leaf. If it has no marked vertices (vertices with such a leaf), partition the cycle into adjacent pairs or triples, possible at every length ≥2. Otherwise match each marked vertex to its leaf. Each intervening run of length ≥2 partitions into pairs and triples; a singleton joins the marked vertex that follows it in the cycle's direction. Each marked vertex absorbs at most one such singleton. This also works on a mutual pair (directed cycle of length two). The kept edges are disjoint copies of K₂ or P₃ and cover every mandatory vertex. This proves 4⇒2 constructively.

The relationship with the classical [Akiyama–Avis–Era factor criterion](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/0397-01.pdf) is direct: when U=V(D), this is the isolated-vertex cut and its spanning path factor. The use here is the triangle-codegree slice with optional private vertices. A bipartite max-flow supplies either an assignment or a Hall witness. A failed Hall set X yields an explicit isolated-vertex obstruction by taking S=N_D(X₀) as above.

## A local rule and two hostile probes

**Corollary.** If each triangle has a private edge or at least two edges lying in exactly two triangles, then the #151 bound holds. In fact, for any cut S each isolated mandatory vertex sends at least two edges to S, which can accept at most 3|S| edges. Hence the count of these vertices is at most 3|S|/2, stronger than the needed 2|S|. For the last implication, any independent set of size H(n) in the resulting red graph omits a vertex from every original nontrivial maximal clique. Its complement is the desired transversal.

- One doubled edge can already be enough. Start from a triangle, attach one new tip along one edge and four along each of its other two edges (each tip adjacent only to that edge's endpoints). Its central triangle has codegrees (2,5,5). Its reciprocal sum is 9/10, so the reciprocal-codegree test does not apply; the matching goes to the private tip on its one doubled edge. The two tests are useful in different regimes.
- Having **one** usable edge per triangle is not enough for the blue-frozen certificate. Along each edge of a central triangle attach one tip; along each of the two new edges of each tip triangle, attach two further tips. Each attachment uses a fresh vertex and only two incident edges. The dual D has a K₁,₃ on four mandatory triangles; the other triangles are private and have no D neighbors. Deleting the center isolates three mandatory leaves but gives only two slots. The obstruction concerns the frozen-blue certificate, not the Erdős inequality. In fact, this 18-vertex graph is properly 3-colorable by extending each attached tip with the unused color. Coloring red the edges between colors 1 and 2 hits all its triangles, which are all its nontrivial maximal cliques.

The [odd-cycle incidence read for apex masks](lagrange_apex_complement_moments_odd_cycle_law_20261212.md) fixes exact target degrees in a weighted graph. Here the dual only requires one or two incidences; an odd cycle can be cut into pairs and triples without retaining its orientation. The [frozen line-graph seam](erdos151_line_graph_star_seam_frozen_matchings_erdos_20261212.md) similarly converts shared local choices to matched resources, but its root stars and its triangle-pins are different objects. A next test is to let a high-codegree edge turn red and track all triangles changed by that single move; the isolated-vertex obstruction says exactly which frozen leaves need rescue but does not settle whether the rescues can be made compatible.

## Exact replay

This checks all marked simple duals through five vertices, including some not realizable as triangle duals, and all labeled K₄-free graphs through six vertices. Compare the cut test with literal red-subset feasibility; also check both witnesses above. The all-size proof is the matching and rounding argument.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m);};
const pop=x=>x.toString(2).replaceAll("0","").length;
function solve(n,E,privateMask){
 const neighbor=R(n).map(()=>0);
 for(const [i,j] of E){neighbor[i]|=1<<j;neighbor[j]|=1<<i;}
 const all=(1<<n)-1;
 for(let s=0;s<=all;s++){
  let t=0;for(let i=0;i<n;i++)if(!((s|privateMask)>>i&1)&&!(neighbor[i]&(all^s)))t++;
  if(t>2*pop(s))return false;
 }
 return true;
}
function brute(n,E,privateMask){
 for(let x=0;x<1<<E.length;x++){
  const d=R(n).map(()=>0);
  for(let j=0;j<E.length;j++)if(x>>j&1)for(const i of E[j])d[i]++;
  if(d.every((k,i)=>k<=2&&(k>0||(privateMask>>i&1))))return true;
 }
 return false;
}
const pairs=n=>R(n).flatMap(i=>R(i).map(j=>[j,i]));
let abstract=0;
for(let n=0;n<=5;n++){
 const p=pairs(n);
 for(let a=0;a<1<<p.length;a++){
  const E=p.filter((_,i)=>a>>i&1);
  for(let b=0;b<1<<n;b++){ck(solve(n,E,b)===brute(n,E,b),"abstract dual");abstract++;}
 }
}
function dual(n,E){
 const id=new Map(E.map(([i,j],e)=>[n*i+j,e]));
 const at=(i,j)=>id.get(n*i+j);
 const T=[],deg=E.map(()=>[]);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const edges=[at(a,b),at(a,c),at(b,c)];if(edges.some(e=>e===undefined))continue;
  for(let d=c+1;d<n;d++)if([a,b,c].every(v=>at(v,d)!==undefined))return null;
  for(const e of edges)deg[e].push(T.length);T.push(edges);
 }
 return {T,deg,E2:deg.filter(x=>x.length===2),privateMask:deg.filter(x=>x.length===1).reduce((m,[i])=>m|(1<<i),0)};
}
function literal(D){
 const free=D.deg.map((x,i)=>x.length>0&&x.length<=2?i:-1).filter(i=>i>=0), at=new Map(free.map((e,i)=>[e,i]));
 const masks=D.T.map(es=>es.reduce((m,e)=>m|(at.has(e)?1<<at.get(e):0),0));
 for(let y=0;y<1<<free.length;y++)if(masks.every(m=>{const p=pop(y&m);return p===1||p===2;}))return true;
 return false;
}
let actual=0;
for(let n=0;n<=6;n++){
 const p=pairs(n);
 for(let x=0;x<1<<p.length;x++){
  const E=p.filter((_,i)=>x>>i&1),D=dual(n,E);if(!D)continue;
  ck(solve(D.T.length,D.E2,D.privateMask)===literal(D),"graph triangles");actual++;
 }
}
function witness(star){
 let n=3,E=[[0,1],[0,2],[1,2]];
 const attach=(i,j)=>{E.push([i,n],[j,n]);return n++;};
 if(star){
  for(const [i,j] of E.slice()){const v=attach(i,j);for(let k=0;k<2;k++){attach(i,v);attach(j,v);}}
 }else{
  attach(1,2);for(let k=0;k<4;k++){attach(0,1);attach(0,2);}
 }
 const d=dual(n,E);return [n,solve(d.T.length,d.E2,d.privateMask),E.length];
}
const yes=witness(false),no=witness(true);
ck(yes[1]&&!no[1],"hostile examples");
console.log({abstract,actual,yes,no});
```
