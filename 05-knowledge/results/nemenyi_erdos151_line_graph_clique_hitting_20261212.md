# A triangle-free clique-hitting subgraph of every line graph

Inspired by [Hadamard's low triangle-incidence certificate](https://github.com/eliottcassidy2000/math/blob/923eb01b051a6207e4af8d2c780da8ad92a0be88/05-knowledge/results/hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md), but with no codegree bound: every line graph of a finite loopless multigraph has a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge. In particular it satisfies [Erdős #151](https://www.erdosproblems.com/151), which remains open in general.

Let H first be simple. Each edge of L(H) joins two H-edges meeting at a unique center v, and each triangle of L(H) is either in a single star or comes from a triangle of H. These also give all maximal cliques: any pairwise intersecting set of at least three edges either shares a vertex or is exactly a 3-cycle. A star with at least three spokes is maximal, and a two-spoke star is maximal exactly when its outer vertices are not adjacent.

Order V(H). For each triangle a<b<c of H, color the corresponding wedge at middle vertex b red. This hits every triangle clique. In any star the red wedges join lower to higher neighbors, so they form a bipartite subgraph there. Now consider exactly the maximal stars that have no red wedge. A two-spoke star of this kind supplies one safe wedge: it is not in any H-triangle. Each larger such star supplies at least three alternative wedges. Two candidate wedges can conflict only if they are the two nonmiddle wedges of the same H-triangle; using both would create an all-red triangle. Every candidate conflicts with at most one other. Let each conflicting pair be one resource and each unmatched candidate its own resource. Each resource meets at most two stars, and each larger unhit star meets at least three resources. The mandatory safe wedges of two-spoke stars use private resources. Hall gives distinct resources for all larger unhit stars. Add one wedge at each unhit star from its assigned resource.

Every star is now hit, and the newly hit stars have just one red wedge, so they contain no red triangle. An H-triangle gives exactly the original middle wedge and at most one more red. Hence the red subgraph is triangle-free. It uses exactly t(H) plus the number of initially unhit nontrivial maximal star cliques, and the construction runs in polynomial time.

For a loopless multigraph, parallel classes replace the vertices of the simple-support line graph by cliques of true twins. Lift the red subgraph on the support by taking complete bipartite red edges along every red adjacency and keeping the replacement cliques internally blue. No new red triangle appears; any maximal clique projecting onto at least two support vertices has a red edge. An isolated support vertex with a replacement clique of size at least two gets one internal red edge. This proves the stated multigraph extension. An independent set in the red spanning graph avoids every nontrivial maximal clique, giving the stated #151 bound by the definition of H(n).

This certificate does not claim a two-coloring with *all* triangles bichromatic. The line graph of the six-leaf star is K₆, already a counterexample to that stronger claim, but has a one-edge certificate.

## Replay
The construction is checked on all 33,867 labeled simple roots of orders one through six against 214,900 independently listed nontrivial maximal cliques of their line graphs. The script lists all such cliques by recursion rather than invoking the star/triangle classification to validate the output.

```js
function check(n,E) {
  const M=E.length, H=Array.from({length:n},()=>new Int8Array(n).fill(-1));
  E.forEach(([a,b],i)=>{H[a][b]=H[b][a]=i;});
  const adj=new Int32Array(M), red=new Int32Array(M);
  function mark(i,j){red[i]|=1<<j;red[j]|=1<<i;}
  for(let i=0;i<M;i++)for(let j=0;j<i;j++)
    if(E[i].some(v=>E[j].includes(v))){adj[i]|=1<<j;adj[j]|=1<<i;}
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
    if(H[a][b]>=0&&H[b][c]>=0&&H[a][c]>=0)mark(H[a][b],H[b][c]);
  const lists=new Map(), mate=new Map(), chosen=new Map();
  for(let a=0;a<n;a++){
    const N=Array.from({length:n},(_,i)=>i).filter(i=>H[a][i]>=0);
    if(N.length<2||N.length===2&&H[N[0]][N[1]]>=0)continue;
    const star=N.reduce((r,i)=>r|(1<<H[a][i]),0);
    if(N.some(i=>red[H[a][i]]&star))continue;
    const C=new Map;
    for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++){
      let u=N[i],v=N[j],x=H[a][u],y=H[a][v];
      const key=H[u][v]<0?1000+x*M+y:
        [a,u,v].reduce((r,i)=>r|(1<<i),0);
      C.set(key,[x,y]);
    }
    lists.set(a,C);
  }
  function match(a,seen){
    for(const [key,X] of lists.get(a)){
      if(seen.has(key))continue;seen.add(key);
      if(!mate.has(key)||match(mate.get(key),seen)){
        mate.set(key,a);chosen.set(a,X);return true;
      }
    }
    return false;
  }
  for(const a of lists.keys())if(!match(a,new Set))throw Error("Hall");
  for(const [i,j] of chosen.values())mark(i,j);
  for(let i=0;i<M;i++)for(let j=0;j<i;j++)
    if((red[i]>>j&1)&&(red[i]&red[j]))throw Error("red triangle");
  let cnt=0;
  function maximal(R,P,X){
    if(!(P|X)){
      if(!(R&(R-1)))return;
      let ok=false;
      for(let i=0;i<M;i++)if((R>>i&1)&&(R&red[i]))ok=true;
      if(!ok)throw Error("maximal clique unhit");
      cnt++;return;
    }
    while(P){
      const l=P&-P,i=31-Math.clz32(l);
      maximal(R|l,P&adj[i],X&adj[i]);P^=l;X|=l;
    }
  }
  maximal(0,(1<<M)-1,0);return cnt;
}
let graphs=0,cliques=0;
for(let n=1;n<=6;n++){
  const P=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)P.push([a,b]);
  for(let m=0;m<1<<P.length;m++){
    cliques+=check(n,P.filter((_,i)=>m>>i&1));graphs++;
  }
}
if(graphs!==33867)throw Error(graphs);
console.log({graphs,cliques});
```
