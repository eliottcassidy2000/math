# The exact red optimum for line graphs of K₄-free roots and a triangle-capacity class
December 12, 2026. [Nemenyi's line-graph certificate](nemenyi_erdos151_line_graph_clique_hitting_20261212.md) hits every maximal clique and remains triangle-free by choosing a middle wedge in each root triangle and filling unhit stars. For a large class of simple roots, the minimum possible red count has a matching formula; an order on the vertices need not attain it.

Let H be simple. Let t be its number of triangles, S the root vertices whose nontrivial stars are maximal cliques of L(H), and ν the maximum matching size in the triangle-to-S incidence graph. Thus S consists of vertices of degree at least three and degree-two vertices whose two neighbors are nonadjacent. Write τ for the fewest edges in a triangle-free spanning red graph that hits each nontrivial maximal clique of L(H). Then always

    τ ≥ t + |S| − ν.

**Equality** holds if H is K₄-free, or if its triangles can each be assigned a center with at most two triangles assigned to each root vertex. The second hypothesis can be checked by matching with duplicate vertex slots. It holds, for example, if every root vertex lies in at most six root triangles, which includes all roots of maximum degree at most four. No degree or codegree cap is needed in the K₄-free-root case.

## Proof

Each wedge of a simple root has a unique center, and belongs to at most one root triangle. Pick any one red wedge in each root triangle. The chosen set has t edges, and covers at most ν distinct required stars: match each star it hits to one of the triangles that supplies its wedge. Each other red edge can hit at most one remaining star. This proves the lower bound, even if a triangle receives two red wedges.

For an upper bound, first choose a maximum matching to S and assign its matched triangles to their matched centers. In the K₄-free case assign every other triangle arbitrarily to one of its vertices. No unmatched triangle can touch an unmatched S-vertex, or the matching would not be maximum. Thus exactly ν required stars are covered. Red wedges chosen so far cannot form a triangle in a star: three such wedges on three spokes would force the three outer neighbors to be pairwise adjacent, making a root K₄. Nor can they form a red root-triangle clique, which has precisely one selected wedge.

In the two-slot case, give every root vertex two slots, with the first slot of each S-vertex reserved for the original maximum matching. Extend that matching in the larger incidence graph to saturate all triangle vertices; this is possible by hypothesis and an augmenting path never unmatches an occupied slot. There might be additional occupied slots, but no new required center beyond the original ν, by the lower-bound matching argument. Again the chosen red graph contains no red triangle: each star has at most two selected red edges, and each root-triangle clique just one. The incidence Hall inequalities with two slots follow from 3|T|≤6|N(T)| whenever each vertex belongs to at most six triangles.

Now use Nemenyi's resource matching just for the |S|−ν still-empty stars. A degree-two required star has one private safe wedge. Each larger empty star has at least three candidate wedges; the only conflicts are pairs of candidates at the two unchosen centers of one root triangle. A conflict pair is one resource, and any other wedge is its own resource. Each resource touches at most two stars, and each larger empty star has at least three distinct resources. Hall selects one wedge per empty star with no conflict. This cannot create a red star triangle, since newly hit stars have only one red wedge. It cannot create a red root-triangle clique either. The exact bound follows.

For H=K₅ there are ten root triangles and five required stars, ν=5, and the two-slot condition holds. So the minimum is ten on L(K₅). Every middle-wedge construction initially misses the first and last root vertices and uses twelve reds after filling those empty stars. This is a strict optimization gain within the same clique-hitting model, not an improvement claim for all line graphs.

## Replay

Independently enumerates maximal cliques and all relevant red choices in line graphs of the 1,099 labeled roots through order five. It verifies 3,956 nontrivial maximal cliques across the roots and the predicted optimum on every root in this range (including K₅).

```js
let roots=0,cliques=0,nodes=0;
for(let n=1;n<=5;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let w=0;w<1<<pairs.length;w++){
  const E=pairs.filter((_,i)=>w>>i&1),m=E.length;
  const A=Array.from({length:n},()=>Array(n).fill(-1));E.forEach(([u,v],i)=>A[u][v]=A[v][u]=i);
  let k4=false,Ts=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]>=0)for(let k=j+1;k<n;k++)if(A[i][k]>=0&&A[j][k]>=0){
   Ts.push([i,j,k]);for(let l=k+1;l<n;l++)if([i,j,k].every(v=>A[v][l]>=0))k4=true;
  }
  
  const required=Array.from({length:n},(_,i)=>i).filter(i=>{
   const N=A[i].flatMap((z,j)=>z<0?[]:[j]);
   return N.length>=3||N.length===2&&A[N[0]][N[1]]<0;
  });
  const M=new Map();function mat(t,seen){
   for(const v of Ts[t])if(required.includes(v)&&!seen.has(v)){
    seen.add(v);if(!M.has(v)||mat(M.get(v),seen)){M.set(v,t);return true;}
   }return false;
  }Ts.forEach((_,i)=>mat(i,new Set()));
  const want=Ts.length+required.length-M.size;
  const L=Array.from({length:m},()=>Array(m).fill(-1));let l=0;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(E[i].some(x=>E[j].includes(x)))L[i][j]=L[j][i]=l++;
  const all=[],tri=[];
  for(let B=1;B<1<<m;B++){
   const S=Array.from({length:m},(_,i)=>i).filter(i=>B>>i&1);if(S.length<2||S.some((u,i)=>S.slice(i+1).some(v=>L[u][v]<0)))continue;
   const red=S.reduce((z,u,i)=>S.slice(i+1).reduce((y,v)=>y|1<<L[u][v],z),0);
   if(S.length===3)tri.push(red);
   if(Array.from({length:m},(_,i)=>i).every(v=>(B>>v&1)||S.some(u=>L[u][v]<0)))all.push(red);
  }
  let best=1+l;const seen=new Set;
  function rec(R,k){
   if(k>=best||seen.has(R)||tri.some(b=>(b&R)===b))return;seen.add(R);nodes++;
   const B=all.find(b=>!(b&R));if(!B){best=k;return;}
   for(let b=B;b;b&=b-1)rec(R|(b&-b),k+1);
  }
  rec(0,0);if(best!==want)throw Error(JSON.stringify({n,w,want,best}));
  roots++;cliques+=all.length;
 }
}
console.log({roots,cliques,nodes});
```
