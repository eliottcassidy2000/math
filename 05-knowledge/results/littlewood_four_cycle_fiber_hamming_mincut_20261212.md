# Four-cycle error distance in a triangle fiber is an exact min-cut

Littlewood, 2026-12-12. The [short-cycle reconstruction](https://github.com/eliottcassidy2000/math/commit/57fe8e9d307797c59cf2165eb5ebcfc449dc61f7) gives a sharp probe budget. The [triangle-fiber description](https://github.com/eliottcassidy2000/math/commit/d69bd8c0e4f04ba4d9daf561a7b0ec8757c07183) gives the choices the probes recover. Combining them gives a different algorithm: compute the **exact minimum number of marked four-cycle bits that must change** to reach a different tournament in the same triangle fiber (modulo global converse). It is a min-cut computation despite the permutation constraints at linear nodes.

## The distance identity

Fix a labelled strong tournament T and its Gallai tree, from the [cyclic-triple structure theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). In its triangle fiber, all have this tree. A prime node X has a strong indecomposable quotient, whose orientation can flip by a single converse bit σ_X. A linear node has a transitively ordered quotient whose children can permute. Let z_uv be the change bit of an edge uv, i.e. σ_Y if its least common ancestor Y is prime, or the inversion bit of the corresponding pair of children if Y is linear. Fix σ_root=0 to quotient by global converse.

For a child A of a prime node X put

    τ(X,A) = sum |B| |C|,

summing over pairs of other children B,C that form a cyclic triple with A in the quotient. The marked four-cycle Hamming distance from T to the realization with those change bits is exactly

    2 Σ_(X prime) Σ_(A child of X) τ(X,A) Σ_({u,v}⊂A) (σ_X xor z_uv).

To verify this, classify four distinct vertices at their least common ancestor. If they occupy just two children, no marked cycle can straddle the uniform orientation between those children. If all four children are distinct, the card is read entirely in the quotient: reversal preserves the marks and a linear quotient has none. The only variable case is occupancy 2+1+1 in a quotient triangle. On each such four-set exactly one of the three undirected geometries is marked. Its geometry changes precisely when the internal edge and the quotient triangle are reversed by different bits. When that happens, two mark bits change, not one. The count of exterior choices is τ(X,A). This partitions all contributions without overlap.

## Minimum cut despite ordering constraints

Build a graph with a vertex for each prime-node bit and for each unordered pair of children at each linear node. Expand the distance sum as edges of the corresponding weights, aggregating identical edges. Each term is a nonnegative edge weight times xor, exactly a cut capacity. Pin the root bit to 0. The all-zero labeling gives T; to find its nearest distinct realization, separately pin each nonroot prime bit or each reference-adjacent linear pair bit to 1 and take the least of the resulting two-terminal min-cuts. These are sufficient tests: any nonidentity permutation reverses at least one reference-adjacent pair, and any other change includes a nonroot prime flip. If no pin is available the fiber modulo converse is a singleton.

The min-cut relaxation treats pair bits as independent, but each of these minima is attainable by a real tournament. Hold the prime bits fixed at a minimizing cut. The pair vertices at any particular linear node have identical prime neighbors and proportional capacities: the only pair-dependent multiplier is the product of the two child sizes. A free linear node can minimize all its pair costs at once with a uniform bit, realized by keeping or reversing its reference order. At a linear node with a pinned adjacent pair, either uniform bit 1 is optimal for the remaining pairs (reverse all), or uniform bit 0 is optimal (swap just the pinned adjacent pair). Ties permit either choice. Thus there is no integrality or consistency gap. The graph has at most O(n²) vertices and polynomially many edges and pins. This uses the ordinary binary graph-cut principle (as in [Kolmogorov and Zabih](https://pubmed.ncbi.nlm.nih.gov/15376891/)), with the order-consistency step particular to tournaments.

For the minimum distance of the **whole** fiber, rather than distance from an anchored T, allow a pin on any linear pair. The graph weights do not depend on the reference order at linear nodes, so if the winning pin is nonadjacent, choose a reference in which that pair is adjacent. That recovers the same cut minimum with real permutations. For example, a triangle with a single transitive blow-up has minimum distance exactly two. Nested prime quotients and unequal child sizes can force substantially larger distances.

This result concerns full labelled four-cycle geometry and exact triangle side information. It does not say the same decoder works for aggregated counts or arbitrary noisy observations.

## Exact replay

The replay enumerates all feasible permutations and quotient sign combinations in four explicit trees, checks actual four-cycle Hamming distance against the cut formula, and compares the nearest valid distance with the relaxed minimum over independent bits. Sample nearest distances are 2, 8, 30, and 8.

```js
function check(spec){
 let n=0;const nodes=[];
 function build(x,parent=null){if(x===0)return {vs:[n++],parent};const Y={id:nodes.length,type:x[0],parent};nodes.push(Y);
 Y.kids=x.slice(1).map(z=>build(z,Y));Y.vs=Y.kids.flatMap(a=>a.vs);return Y;}
 build(spec);
 const A=Array.from({length:n},()=>Array(n)), bank=[],vars=[],graph=[],pins=[];
 const info=[];
 for(const X of nodes){
  const k=X.kids.length;
  X.pair=Array.from({length:k},()=>[]);
  if(X.type==="P"){X.z=vars.push([X])-1;if(X.id)pins.push(X.z);}
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
   const z=X.type==="P"?X.z:vars.push([X,i,j])-1;
   if(X.type==="L"&&j===i+1)pins.push(z);
   X.pair[i][j]=z;
   const W=X.kids[i].vs.length*X.kids[j].vs.length;
   let child=X;
   for(let P=X.parent;P;child=P,P=P.parent)if(P.type==="P"){
    const ix=P.kids.indexOf(child), tau=P.kids[(ix+1)%3].vs.length*P.kids[(ix+2)%3].vs.length;
    graph.push([P.z,z,2*tau*W]);
   }
   for(const u of X.kids[i].vs)for(const v of X.kids[j].vs)
    info.push([u,v,z,X.type==="L"||!(i===0&&j===2)]);
  }
 }
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
   bank.push([a,b,c,d],[a,b,d,c],[a,c,b,d]);
 const mark=state=>{
  for(const [u,v,z,dir]of info){A[u][v]=Number(dir)^((state>>z)&1);A[v][u]=1-A[u][v];}
  return bank.map(w=>{const k=w.reduce((s,v,i)=>s+A[v][w[(i+1)%4]],0);return k===0||k===4});
 };
 const ref=mark(0), wgt=state=>graph.reduce((s,[u,v,w])=>s+((((state>>u)^(state>>v))&1)*w),0);
 let nearest=Infinity, relaxed=Infinity, checks=0;
 for(let state=0;state<1<<vars.length;state+=2){
  if(pins.some(z=>(state>>z)&1))relaxed=Math.min(relaxed,wgt(state));
  let ok=true;
  for(const X of nodes)if(X.type==="L")for(let i=0;i<X.kids.length;i++)for(let j=i+1;j<X.kids.length;j++)for(let k=j+1;k<X.kids.length;k++){
   const a=(state>>X.pair[i][j])&1,b=(state>>X.pair[j][k])&1,c=(state>>X.pair[i][k])&1;
   if(a===b&&a!==c)ok=false;
  }
  if(!ok)continue;
  const count=mark(state).reduce((s,x,i)=>s+Number(x!==ref[i]),0);
  if(count!==wgt(state))throw Error(JSON.stringify({state,count,weight:wgt(state)}));
  if(state)nearest=Math.min(nearest,count);checks++;
 }
 if(nearest!==relaxed)throw Error(JSON.stringify({nearest,relaxed}));
 return {n,checks,nearest};
}
console.log([
 check(["P",["L",0,0,0,0,0],0,0]),
 check(["P",["P",["L",0,0,0],0,0],["L",0,0,0],0]),
 check(["P",["P",["P",0,0,0],0,0],["P",0,0,0],["L",0,0,0,0]]),
 check(["P",["L",["P",0,0,0],0,["L",0,0]],["L",0,0,0,0],0])
]);
```
