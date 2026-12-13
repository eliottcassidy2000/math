# Erdős #151 holds on line graphs: a depth-first certificate

**Status: PROVED for line graphs of finite simple graphs, including independent blow-ups.** Write β(G) for the maximum size of a vertex set containing no inclusion-maximal clique of size at least two. Write H(n) for the minimum independence number of an n-vertex triangle-free graph. [Erdős #151](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean) asks whether β(G)≥H(n) for every n-vertex graph. The following proves the inequality in a graph class, not in general.

For every root graph B, the line graph G=L(B) has a spanning triangle-free edge subgraph J that contains an edge of every nontrivial maximal clique of G. This is stronger than the numerical inequality, and its construction is elementary.

## Depth-first orientation and the one-deletion rule

In each nontrivial component of B choose a DFS root as follows: choose a leaf if there is one; otherwise choose a vertex on a cycle. Orient each DFS tree edge away from its root, and every nontree edge from descendant to ancestor. Undirected DFS has no nontree cross edges: when the earlier endpoint first encounters a still-unvisited endpoint, that endpoint is visited inside the earlier endpoint's DFS subtree.

Every vertex of degree at least two has both an incoming and an outgoing edge. A nonroot has an incoming parent edge. If it has a child, it has an outgoing tree edge; if it has none, all its other neighbors are ancestors, giving an outgoing back edge. A leaf root does not need both. A root on a cycle has two neighbors in the same connected component after its removal, so only one can become a DFS child and at least one sends a back edge to the root. It also has an outgoing child edge.

First put two incident edges of B adjacent in J when one enters and one leaves their common vertex. For every directed triangle in B, delete the corresponding J edge at the **deepest** vertex of the directed triangle. In such a triangle the edges must be two successive downward tree edges and one upward edge to the grandparent: an upward step climbs at least one level and every downward step descends exactly one. The three levels can sum to zero in three steps only by descending twice and ascending twice in one step. Thus any vertex is deepest in at most one directed triangle, using its unique parent and grandparent.

## Check every clique type

In a line graph of a simple graph, three pairwise incident edges either meet at a common vertex or form a triangle in the root graph. In the first case their J edges lie in a bipartite cut (incoming against outgoing), so cannot form a triangle. In the second case a transitive orientation contributes exactly one J edge, at its mixed middle vertex. A cyclic orientation contributes three before deletion and two after it. Each J edge has a unique root common vertex; those coming from a root triangle cannot also belong to a different root triangle. Thus every root triangle remains hit and J is triangle-free.

All maximal cliques of size at least two are root-vertex stars or root triangles. For a maximal star of degree ≥3, both orientations occur and its local cut has at least two edges; deleting at most one leaves an edge. At degree two it originally has one J edge. That edge could only be deleted if the root edges belong to a triangle, in which case this star is not maximal. Thus every required star is hit.

Now an independent set of J contains no whole maximal clique of G, and its size can be at least H(n). For an independent false-twin blow-up of G with positive group sizes, blow up J by the same groups. The result remains triangle-free. Each maximal nontrivial clique of the enlarged graph uses one vertex per member of a maximal base clique and therefore contains a lifted J edge. The same argument proves #151 there, or equivalently supplies the weighted version on this class.

## Tournament view and exact check

On a complete root graph, DFS has a single path, and the orientation is a literal tournament with consecutive path edges forward and all longer arcs backward. Its directed triangles are exactly the n−2 consecutive triples. The certificate uses that marked orientation and the incident-edge map, not an unmarked tournament class: arbitrary reorienting could cause many triangle deletions at one star. The cycle-root mark also matters; it prevents an unhit large root star.

The finite replay checks every labelled simple root graph through six vertices (33,867 total), testing triangle-freeness and the full star/triangle hit conditions independently of the proof.
```js
function witness(n,E){
 const nbr=Array.from({length:n},()=>[]),eidx=Array.from({length:n},()=>Array(n).fill(-1));
 E.forEach(([a,b],i)=>{nbr[a].push(b);nbr[b].push(a);eidx[a][b]=eidx[b][a]=i;});
 const par=Array(n).fill(-1),tin=Array(n).fill(-1),Q=Array.from({length:E.length},()=>new Set()),sets=[];let timer=0;
 function visit(u){tin[u]=timer++;for(const v of nbr[u])if(tin[v]<0){par[v]=u;visit(v);}}
 function flood(u,cc,seen){seen.add(u);cc.push(u);for(const v of nbr[u])if(!seen.has(v))flood(v,cc,seen);}
 let seen=new Set();
 for(let u=0;u<n;u++)if(!seen.has(u)){const c=[];flood(u,c,seen);if(c.length<=1){visit(u);continue;}
  let root=c.find(v=>nbr[v].length===1);
  if(root===undefined){
    root=c.find(v=>{const R=new Set([v]);for(const w of nbr[v]){if(R.has(w))return true;flood(w,[],R);}return false;});
    if(root===undefined)throw Error("no cycle root");
  }
  visit(root);
 }
 function out(u,v){return par[v]===u||(par[u]!==v&&tin[u]>tin[v]);}
 function add(i,j){Q[i].add(j);Q[j].add(i);}
 for(let u=0;u<n;u++)for(const v of nbr[u])for(const w of nbr[u])if(v<w){
   if(out(u,v)===out(u,w))continue;
   if((par[u]===v&&par[v]===w)||(par[u]===w&&par[w]===v))continue;
   add(eidx[u][v],eidx[u][w]);
 }
 for(let u=0;u<n;u++)if(nbr[u].length>=2){
  if(nbr[u].length===2&&eidx[nbr[u][0]][nbr[u][1]]>=0)continue;
  sets.push(nbr[u].map(v=>eidx[u][v]));
 }
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(eidx[u][v]>=0)
 for(let w=v+1;w<n;w++)if(eidx[u][w]>=0&&eidx[v][w]>=0)sets.push([eidx[u][v],eidx[u][w],eidx[v][w]]);
 for(const C of sets)if(!C.some(i=>C.some(j=>Q[i].has(j))))throw Error("missed");
 for(let i=0;i<Q.length;i++)for(const j of Q[i])if(i<j)
 for(const k of Q[j])if(j<k&&Q[k].has(i))throw Error("triangle");
}
let total=0;
for(let n=1;n<=6;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let m=0;m<2**E.length;m++){witness(n,E.filter((_,i)=>(m>>i)&1));total++;}
}
if(total!==33867)throw Error(total);
```
