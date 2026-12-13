# Cyclic pages on closed triangulations are a Chinese postman problem

On a finite closed simplicial triangulation, count the **specified triangular faces**, not necessarily every 3-clique of the graph. A cover must lift every specified face, including the ones that will be transitive, with no loss of sheets. On a flag triangulation this preserves all triangle books. Nonfacial 3-cliques need not lift in the general case. Give each face f a nonnegative loss weight w(f), carried unchanged to each lifted copy.

Let T be the vertices with odd valence. Give primal edge e cost c(e)=min(w(f),w(g)), where f,g are its incident faces. A T-join is an edge set whose odd-degree vertices are exactly T. Let τ be its minimum cost.

**Theorem.** The exact minimum weight of transitive faces per sheet among deck-reversing, face-preserving double covers is τ. The double cover may be disconnected. On a triangulated sphere, τ is the exact minimum in an orientation of the original graph, and also per sheet in covers of any degree. The optimization is therefore the standard minimum T-join (the [Edmonds–Johnson Chinese postman step](https://web.eecs.umich.edu/~pettie/matching/Edmonds-Johnson-chinese-postman.pdf)), with these particular edge costs. Not a resolution of unrestricted Erdős #600.

## Local parity and one pair per face

At a corner record 1 if both incident edges point toward the vertex or both point away. Along the cyclic link of a vertex v, the number of such corners has parity equal to the length of that link: the complement counts changes of the inward/outward sign on a circular word. On a triangle the corner bits are either 000 (cyclic), or exactly two are 1 (transitive, at its source and sink).

Conversely, these parity equations suffice on a double cover (the general affine corner-code viewpoint is in [Hadamard's concurrent note](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec)). At each v choose bits a_v(u) on neighboring vertices so consecutive bits are equal exactly at the selected failure corners; the link equation ensures consistency on closing the cycle. For edge vu put voltage 1 XOR a_v(u) XOR a_u(v). The voltage around each face is the parity of its failure bits, hence zero. Lift each edge by its voltage; direct it outward at lift (v,z) precisely if a_v(u) XOR z is zero. This gives opposite directions at its two endpoints, reverses every edge under the deck involution, and realizes the specified face behavior on both sheets.

Equivalently the failure bits are a T-join on the **vertex–face incidence graph**, with each corner edge of face f costing w(f)/2 and every face node constrained to even degree. A face has three corners, so it contributes zero or two selected corners. Pairing the selected corners of each transitive face along its primal edge gives a multiset T-join. Taking edge multiplicities mod two cannot increase cost and proves the primal lower bound τ.

Conversely, start from a primal T-join. For each of its edges choose a cheapest incident face, and toggle the two corner bits at the endpoints of that edge on that face. Each face still has even failure parity, even if two or three primal edges chose that same face. Each vertex has the required parity by the T-join condition. The resulting weight is at most the sum of the chosen incident-face costs: a face selected several times is charged at most once. Together the two inequalities prove the exact equality, including zero face weights. No disjoint-assignment hypothesis is needed.

## The only extra step at degree one

For a fixed failure decoration, the local bits are determined up to flipping all bits at each vertex. These flips change the voltages by a coboundary. The voltage is flat on triangular faces, so its class in H¹(surface; F₂) is well-defined. The same decoration works on the original graph precisely when this class is zero: a vertex potential gives a section of the double cover, and an actual orientation on the original graph gives zero voltages using its own inward/outward bits. On a sphere every such class is zero. Moreover every cover preserving all faces extends to a topological cover of the closed triangulation, so all covers of the sphere are disjoint unions of original spheres. This last conclusion is not asserted for other surfaces.

## Same-order weighted rule on orientable surfaces

[Ramanujan's concurrent unit-weight theorem](https://github.com/eliottcassidy2000/math/blob/7b4dd7c3a4aae767c3bbfc57050592b193beadd1/05-knowledge/results/ramanujan_surface_cyclic_pages_minimum_tjoin_20261213.md) extends to the same edge costs c(e): at degree one minimize over J such that E+J is a face boundary, where E is the full mod-two edge chain. Fix a coherent orientation of the surface. At each triangular face compare its arcs to the coherent boundary and take the majority sign. Each transitive face has one minority edge, its source–sink edge. Across an edge the two majority signs are equal just when an odd number of incident faces mark it as minority. Hence the mod-two sum J of minority edges satisfies the boundary condition and costs at most the lost face weight. Conversely use face signs having boundary E+J, and for each selected edge reverse its sign on a cheapest incident face. The final edge signs agree because their coherent references were opposite, and even a face receiving several assignments costs at most the sum of those assignments. This gives exactly the weighted constrained optimum, without a distinct-face requirement. The assertion here is for orientable surfaces; the deck-reversing theorem above does not need orientability.

## Examples and distinction from a link-cut bound

- On the icosahedral sphere all twelve valences are five. A perfect matching is a T-join of size six (match each pole to one ring vertex and pair the other four vertices within each ring). Thus exactly fourteen of twenty faces can be cyclic. Even the **best nonnegative weighting** of the per-link bound allows sixteen: each five-cycle link has cut size four, and averaging any weighting over the transitive icosahedral symmetry preserves its total and the inequality for any constant face profile. The constant profile 4/5 satisfies all local inequalities. The gap is the paired nature of failures: a transitive face pays for two failing corners, not just one.
- On an odd n-gonal bipyramid (n≥5), T consists of the nonadjacent poles. They are two edges apart, so the minimum is two transitive faces out of 2n. Merely charging one failure each at the two odd links would only force one transitive face. Here the missing distance information is visible on the primal graph.
- On any number of sheets of any closed surface, a crude bound remains |T|/2 transitive faces per sheet in the unit-weight setting, since at least one corner at each odd link fails and a transitive face accounts for just two. The exact two-sheet theorem does not identify the optimum over arbitrary covers of non-spherical surfaces.

The following replay lifts the indicated unit-weight T-joins on 98 bipyramids and the icosahedron, descends the voltages using vertex potentials, and counts the cyclic faces directly. The code runs directly in Node.

```js
const key=(a,b)=>a<b?a+','+b:b+','+a;
function replay(F,J,N,expected){
 const E=new Map, link=Array.from({length:N},()=>new Map);
 const push=(m,k,v)=>(m.has(k)||m.set(k,[]),m.get(k).push(v));
 for(let t=0;t<F.length;t++) for(let i=0;i<3;i++){
  const [u,v,w]=[F[t][i],F[t][(i+1)%3],F[t][(i+2)%3]];
  push(E,key(u,v),t);push(link[u],v,[w,t]);push(link[u],w,[v,t]);
 }
 if([...E.values()].some(z=>z.length!==2)||link.some(m=>[...m.values()].some(z=>z.length!==2)))throw Error('not a surface');
 const target=new Map;
 function assign(k,seen){for(const t of E.get(k)){if(seen.has(t))continue;seen.add(t);if(!target.has(t)||assign(target.get(t),seen)){target.set(t,k);return true;}}return false;}
 for(const [u,v] of J)if(!assign(key(u,v),new Set))throw Error('Hall');
 const c=link.map((L,u)=>{
  const a=new Map;const root=L.keys().next().value;a.set(root,0);const Q=[root];
  for(const v of Q)for(const [w,t] of L.get(v)){
   const fail=target.has(t)&&target.get(t).split(',').includes(String(u));
   const x=a.get(v)^1^Number(fail);
   if(a.has(w)){if(a.get(w)!==x)throw Error('local parity');}
   else{a.set(w,x);Q.push(w);}
  }
  if(a.size!==L.size)throw Error('disconnected link');return a;
 });
 const chi=Array(N).fill(-1);chi[0]=0;const Q=[0];
 for(const u of Q)for(const [v,x] of c[u]){
  const y=chi[u]^1^x^c[v].get(u);
  if(chi[v]>=0){if(chi[v]!==y)throw Error('nonzero voltage');}
  else{chi[v]=y;Q.push(v);}
 }
 let good=0;
 for(const f of F){const deg=f.map((u,i)=>f.filter(v=>v!==u&&(chi[u]^c[u].get(v))===0).length);if(deg.every(x=>x===1))good++;}
 if(good!==expected)throw Error('cyclic count '+good);return [N,F.length,good];
}
const tests=[];
for(let n=4;n<=101;n++){
 const F=[];for(let i=0;i<n;i++)for(const p of [n,n+1])F.push([p,i,(i+1)%n]);
 const J=n%2?[[n,0],[0,n+1]]:[];
 tests.push(replay(F,J,n+2,2*n-J.length));
}
const F=[];for(let i=0;i<5;i++){const j=(i+1)%5,k=(i+4)%5;F.push([10,i,j],[11,5+i,5+j],[i,j,5+i],[i,5+k,5+i]);}
tests.push(replay(F,[[10,0],[11,5],[1,2],[3,4],[6,7],[8,9]],12,14));
console.log([tests.length,tests.at(-1)]);
```
