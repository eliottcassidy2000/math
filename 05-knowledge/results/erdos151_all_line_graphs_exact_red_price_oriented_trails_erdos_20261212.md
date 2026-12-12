# Erdős #151: exact minimum red selectors for all line graphs

**PROVED.** This removes the K₄-free and two-slot hypotheses from [Heraclitus's line-graph price formula](heraclitus_erdos151_line_graph_exact_red_matching_price_20261212.md), using and crediting [Nemenyi's unmatched star construction](nemenyi_erdos151_line_graph_clique_hitting_20261212.md). It determines the red-selector optimum on line graphs, not unrestricted #151.

## All simple roots: one matching gives the optimum

For a finite simple root H, let T be its triangles, S its required stars (vertices of degree ≥3 or of degree two with nonadjacent neighbors), and ν the maximum matching size in the triangle–S incidence graph. The minimum number of red edges in a triangle-free spanning subgraph of L(H) hitting every nontrivial maximal clique is

    |T| + |S| − ν .

The lower bound is unchanged. Select one red wedge for each root triangle. These |T| wedges are distinct, since a wedge occurs in at most one root triangle. They hit at most ν required stars because any stars they hit can be matched to distinct supplying triangles. Any further red edge hits at most one star.

For the upper bound, start with a maximum matching. At each matched star, pair the two root half-edges of its matched triangle. There is at most one pair at each vertex. We can orient all root edges so each prescribed pair has one incoming and one outgoing edge:

* Link two root edges whenever their half-edges are paired. The graph on root edges has degree at most two, as the two ends of each physical edge occur in at most one pair each.
* Each path or cycle of links is a trail of root edges: at an internal edge, the previous and next links meet it at **opposite** endpoints. Orient all physical edges along their respective trail. Isolated root edges are free. Thus even an odd cycle of links imposes no contradiction (it is a directed physical cycle, not an alternating color constraint).

Choose the red wedge of every matched triangle at its assigned center. In every other triangle, choose any transit vertex, one with incoming and outgoing arcs within the triangle; both possible tournament structures on three vertices have one. All chosen wedges at every center are bipartite between in- and out-neighbors, so no red triangle forms inside an H-star. Every root-triangle clique has exactly one red wedge. Exactly ν required stars are hit: a new star supplied by an unmatched triangle would give another disjoint matching edge.

Now fill each remaining star with one wedge, using Nemenyi's resources. A degree-two required star has a safe private wedge. Each larger empty star has at least three resources (one for each candidate wedge, identifying two candidates only when their simultaneous use would finish a red root triangle). Resources touch at most two stars. Hall assigns distinct resources, and the new stars have only one red wedge each. This proves the formula and gives a polynomial construction. The same proof works if S is **any subset of the required stars**, while all root triangles are still required.

For example on K_n, n≥4, every required star can be matched: each has at least three neighboring triangles, and a triangle has three vertices. The optimum is binom(n,3) for every n≥4, not just for the two-slot size range. A middle-vertex ordering always misses both extreme vertices and pays two additional reds. The proof replaces that global ordering by pairings on named half-edges; a pairing at one end never changes the orientation obligation at the other.

## Loopless multigraph roots: exact reduction to support edges

Let H now be the simple support of a loopless multigraph, and let D be the H-edges with multiplicity at least two. A maximal clique in the multigraph line graph is a maximal support clique with each of its edges expanded to its full parallel class. For any P⊆D containing every isolated support edge in D (isolated as a vertex of L(H)), let H_P=H−P. Let S_P be the originally required stars having no incident edge in P, and let ν_P match triangles of H_P to S_P. Then the exact optimum is

    min_P ( |P| + |T(H_P)| + |S_P| − ν_P ).

An optimum can always be normalized to one internal red edge in each class of P, and one representative per remaining class carrying the red edges of the simple-root solution. Indeed, the internal red edge already hits every maximal clique containing its class, so other red edges touching marked classes can be deleted. The surviving requirements are precisely the root triangles of H_P and the intact required stars S_P. Internal reds are isolated pairs; any cross-class reds used in the construction live on chosen representatives of H_P and are triangle-free. Conversely any feasible palette picks its set P of internally used classes and spends at least |P| there. On the residual clique requirements each selected cross-class wedge still hits at most one root triangle and one intact star. The same incidence matching lower bound applies even if projection would create a red triangle; the lower bound uses only which cliques wedges meet. Thus redundant cross-class edges or extra members of a parallel class cannot improve the formula.

This reduces the optimization to a subset decision on the parallel support edges and ordinary matchings. It is not a claim of polynomial time when those edges are numerous. For a triangle-free support, it specializes to |S| minus the maximum matching size of the parallel edges with both endpoints in S, plus the number of isolated nontrivial parallel classes: each internal mark can serve either one intact star or pair two, and the maximum saving is exactly the size of a matching of pairs.

Since every red selector here is triangle-free and hits all nontrivial maximal cliques, an independent set of size at least H(n) in it gives the #151 inequality for the corresponding line graph.

## Computing the multigraph optimum is NP-hard, even at multiplicity two

Let G be any simple graph on n vertices. Double each of its edges. At each original vertex v add a private triangle v,a_v,b_v made of three **single** edges. In the support H the private vertices have only a degree-two star contained in that private triangle, so no private vertex supplies a required star. For every P in the formula above, each still-intact required star can be matched to its own private triangle; hence |S_P|−ν_P=0. The exact cost is

    n + min_{P⊆E(G)} (|P| + number of triangles in G−P)
      = n + τ_edge-triangle(G),

where τ_edge-triangle is the minimum number of edges hitting all root triangles. For the equality, one inequality uses a full triangle hitting set; the other extends any partial P by at most one edge for each remaining triangle. All parallel classes have size two. No general multigraph hardness is needed in this reduction.

To see hardness of τ_edge-triangle directly, take the cone on a triangle-free graph F. Its triangles correspond exactly to base edges. Selecting cone spokes is equivalent to selecting their endpoints as vertices of F, and any uncovered base edge can be paid for with its own edge; equivalently one may add an endpoint at no larger cost. The minimum equals the vertex cover number of F. For completeness, replacing each edge of an arbitrary vertex-cover instance J by a path of length three gives a triangle-free F with vertex cover number |E(J)|+τ_vertex(J). For a fixed subset of old vertices, the two internal vertices of a replacement path cost one if at least one old end is selected, two if neither is selected. Paying one per uncovered original edge is equivalent to extending to a vertex cover. Thus the hardness is inherited from ordinary vertex cover. The resulting line-graph decision problem is also in NP on these root inputs: list the support stars/triangles, expand their parallel classes, and check the proposed red graph. This gives a genuine separation between polynomial-time exact optimization on simple roots and NP-complete decision at multiplicity two, even though finding some #151 certificate is easy in both cases.

## Replays

The simple-root run checks all 33,867 labeled roots on at most six vertices, independently recovers 214,900 nontrivial maximal cliques, and constructs the exact budgets on K₆ through K₁₆. The multigraph run compares the formula against direct red-mask search on all 729 four-vertex roots with multiplicities 0,1,2.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m);};
function match(rows){
 const col=new Map(),take=R(rows.length).map(()=>-1);
 function aug(i,seen){for(const j of rows[i])if(!seen.has(j)){seen.add(j);if(!col.has(j)||aug(col.get(j),seen)){col.set(j,i);take[i]=j;return true;}}return false;}
 rows.forEach((_,i)=>aug(i,new Set()));return {take,size:col.size};
}
function build(n,E,full=false){
 const M=E.length, A=R(n).map(()=>R(n).map(()=>-1)), N=R(n).map(()=>[]);
 E.forEach(([a,b],i)=>{A[a][b]=A[b][a]=i;N[a].push(b);N[b].push(a);});
 const T=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(A[a][b]>=0)
  for(let c=b+1;c<n;c++)if(A[a][c]>=0&&A[b][c]>=0)T.push([a,b,c]);
 const S=R(n).filter(v=>N[v].length>=3||N[v].length===2&&A[N[v][0]][N[v][1]]<0);
 const required=new Set(S), {take,size}=match(T.map(t=>t.filter(v=>required.has(v))));
 const G=E.map(()=>[]), B=E.map(()=>-1);
 E.forEach(([a,b],i)=>B[i]=-1);
 T.forEach((t,i)=>{
  const v=take[i];if(v<0)return;
  const [a,b]=t.filter(x=>x!==v),e=A[a][v],f=A[b][v],sign=+(E[e][0]===v)^+(E[f][0]===v)^1;
  G[e].push([f,sign]);G[f].push([e,sign]);
 });
 for(let e=0;e<M;e++)if(B[e]<0){
  B[e]=0;const Q=[e];
  for(let q=0;q<Q.length;q++)for(const [f,s] of G[Q[q]]){
   const b=B[Q[q]]^s;if(B[f]<0){B[f]=b;Q.push(f);}else ck(B[f]===b,"orient paired trails");
  }
 }
 const start=e=>E[e][B[e]], red=E.map(()=>new Set()),covered=new Set(),mid=[];
 const wedge=(a,b,v)=>+(start(A[a][v])===v)!==+(start(A[b][v])===v);
 function paint(v,a,b){const e=A[a][v],f=A[b][v];red[e].add(f);red[f].add(e);covered.add(v);}
 T.forEach((t,i)=>{
  const v=take[i]>=0?take[i]:t.find(v=>{const [a,b]=t.filter(x=>x!==v);return wedge(a,b,v);}),[a,b]=t.filter(x=>x!==v);
  ck(wedge(a,b,v),"transit center");mid[i]=v;paint(v,a,b);
 });
 const index=new Map(T.map((t,i)=>[t.join(),i])), S0=S.filter(v=>!covered.has(v)), L=S0.map(v=>{
  const opts=new Map;
  for(let i=0;i<N[v].length;i++)for(let j=i+1;j<N[v].length;j++){
   const [a,b]=[N[v][i],N[v][j]],t=index.get([v,a,b].sort((x,y)=>x-y).join());
   opts.set(t===undefined?"private:"+v+":"+i+":"+j:t,[a,b]);
  }
  return opts;
 });
 const hit=match(L.map(A=>[...A.keys()])).take;
 S0.forEach((v,i)=>{ck(hit[i]!==-1,"star resource");paint(v,...L[i].get(hit[i]));});
 const count=red.reduce((z,N)=>z+N.size,0)/2;
 ck(count===T.length+S.length-size&&S.every(v=>covered.has(v)),"optimal count");
 for(let e=0;e<M;e++)for(const f of red[e])if(f>e)ck(![...red[f]].some(g=>red[e].has(g)),"triangle-free");
 let cliques=0;
 if(full){
  const adj=E.map(e=>E.reduce((z,f,i)=>z|(f!==e&&f.some(v=>e.includes(v))?1<<i:0),0));
  function dfs(C,P,X){
   if(!P&&!X){if(C&(C-1)){ck(R(M).some(i=>(C>>i&1)&&[...red[i]].some(j=>C>>j&1)),"maximal clique");cliques++;}return;}
   while(P){const b=P&-P,j=31-Math.clz32(b);dfs(C|b,P&adj[j],X&adj[j]);P^=b;X|=b;}
  }dfs(0,(1<<M)-1,0);
 }
 return {count,cliques};
}
let all=0,cliques=0;
for(let n=1;n<=6;n++){
 const allE=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)allE.push([a,b]);
 for(let w=0;w<1<<allE.length;w++){const c=build(n,allE.filter((_,i)=>w>>i&1),true);all++;cliques+=c.cliques;}
}
const complete=[];
for(let n=6;n<=16;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 const c=build(n,E);ck(c.count===n*(n-1)*(n-2)/6,"complete exact");complete.push(c.count);
}
ck(all===33867&&cliques===214900,"all six-vertex roots");
console.log({all,cliques,complete});
function formula(n,E,p){
 let best=Infinity;const m=E.length;
 const A=R(n).map(()=>R(n).map(()=>-1)),N=R(n).map(()=>[]);
 E.forEach(([a,b],i)=>{A[a][b]=A[b][a]=i;N[a].push(b);N[b].push(a);});
 const T=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(A[a][b]>=0)
  for(let c=b+1;c<n;c++)if(A[a][c]>=0&&A[b][c]>=0)T.push([a,b,c]);
 const S=R(n).filter(v=>N[v].length>=3||N[v].length===2&&A[N[v][0]][N[v][1]]<0),
 I=E.reduce((z,[a,b],i)=>z|(N[a].length===1&&N[b].length===1&&p>>i&1?1<<i:0),0);
 for(let P=0;P<1<<m;P++)if(!(P&~p)&&(P&I)===I){
  const V=new Set(S.filter(v=>N[v].every(w=>!(P>>A[v][w]&1))));
  const U=T.filter(([a,b,c])=>!(P>>A[a][b]&1)&&!(P>>A[a][c]&1)&&!(P>>A[b][c]&1));
  best=Math.min(best,P.toString(2).replaceAll("0","").length+U.length+V.size-match(U.map(t=>t.filter(v=>V.has(v)))).size);
 }return best;
}
function brute(E,p){
 const V=E.flatMap((e,i)=>p>>i&1?[e,e]:[e]),m=V.length,adj=R(m).map(()=>0),b=R(m).map(()=>R(m).map(()=>0n));let l=0n;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(V[i].some(x=>V[j].includes(x))){adj[i]|=1<<j;adj[j]|=1<<i;b[i][j]=b[j][i]=1n<<l++;}
 const C=[],U=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(b[i][j])for(let k=j+1;k<m;k++)if(b[i][k]&&b[j][k])U.push(b[i][j]|b[i][k]|b[j][k]);
 const ids=z=>R(m).filter(i=>z>>i&1);
 function dfs(S,P,X){
  if(!P&&!X){if(S&(S-1)){const I=ids(S);let B=0n;for(const i of I)for(const j of I)B|=b[i][j];C.push(B);}return;}
  while(P){const a=P&-P,i=31-Math.clz32(a);dfs(S|a,P&adj[i],X&adj[i]);P^=a;X|=a;}
 }dfs(0,(1<<m)-1,0);
 C.sort((a,b)=>a.toString(2).replaceAll("0","").length-b.toString(2).replaceAll("0","").length);
 let best=Infinity;const seen=new Set();
 function rec(z,k){
  if(k>=best||seen.has(z)||U.some(t=>(t&z)===t))return;
  seen.add(z);const g=C.find(t=>!(t&z));if(g===undefined){best=k;return;}
  for(let t=g;t;t&=t-1n)rec(z|(t&-t),k+1);
 }rec(0n,0);return best;
}
const pairs=[];for(let u=0;u<4;u++)for(let v=u+1;v<4;v++)pairs.push([u,v]);
for(let z=0;z<729;z++){
 const E=[];let p=0;
 for(let j=0;j<6;j++){const d=Math.floor(z/3**j)%3;if(d){if(d===2)p|=1<<E.length;E.push(pairs[j]);}}
 ck(formula(4,E,p)===brute(E,p),"multiplicity replay "+z);
}
console.log({multigraphs:729});
```
