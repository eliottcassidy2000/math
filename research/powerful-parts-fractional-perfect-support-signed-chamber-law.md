# Signed chambers for powerful-part graph tails

The [bipartite matching-component law](https://github.com/eliottcassidy2000/math/blob/ce64f2efc22223ee3e47e96b0a97789b4b9dc0d3/research/powerful-parts-bipartite-matching-components-tail-constant.md) uses an ordinary order polytope. For nonbipartite graphs the right replacement is a **signed** order chamber, and the right support is the union of fractional, not integral, perfect matchings. This specializes the [general cover-face constant](https://github.com/eliottcassidy2000/math/blob/307d8190d50653ac2e0690e879d6f61e105a9369/research/erdos367-935-general-cover-face-limit-and-leading-constant.md) to an explicit graph recipe including rational chamber factors.

Let G be any finite simple graph admitting nonnegative edge weights λ with incident sum 1 at every vertex. Test all products X_v X_w≥T of square-powerful parts at distinct fixed integer offsets. Let S be the graph of edges positive in at least one such λ, and b the number of bipartite components of S. On each bipartite component assign signs σ_v=±1 by its two shores. On a nonbipartite component assign no free variable. In the cube [−1,1]^b put

    z_v = σ_v z_j on a bipartite component j;   z_v=0 otherwise.

Let N be the number of signed strict orderings of the b coordinate magnitudes whose generic point satisfies z_v+z_w>0 on every edge outside S. (When b=0 use the single empty ordering.) Then the natural-density probability is asymptotic to

    H · [N/(2^b b!)] · 2^(−b) · (∏ J_i)
      · T^(−|V|/4) (log T)^b.

The J_i are the rational transverse cone integrals of the support components. The log shares are (1+z_v)/2 for z uniform on the admitted cube region. The internal log overshoots obey independent transverse cone laws. No site is forced to log share zero throughout the face, because the all-half allocation is present.

## Why the sign chamber is full dimensional

Average admissible λ to make it strictly positive on S. Write a_e for the edge incidence row. The optimum cover has every edge of S at equality because its total equals |V|/2, and ∑λ_e a_e is the all-ones vector. The homogeneous equality space for S consists of one alternating variable per bipartite component and no variable in a component containing an odd cycle. This follows by transporting signs along edges.

There is a point of this kernel with a_e z>0 on every edge outside S. Otherwise the finite-dimensional alternative for strict linear inequalities gives a nonzero nonnegative combination Σ_(e outside S) t_e a_e which vanishes on the kernel. It is therefore a real combination of the rows supported on S. Subtract a small multiple of that combination from λ on S, and add the same multiple of t on the other edges. The incident sums remain one and all support weights stay positive. Some formerly unsupported edge becomes positive, a contradiction. Scale the strict point into the cube. This proves N>0. The signs of all the leftover forms are fixed inside each chamber of distinct nonzero absolute values, and coordinate permutations and sign flips give those chambers equal volumes. Thus the chamber fraction is exactly N/(2^b b!), including inequalities involving pinned odd components or a leftover edge within a bipartite component.

## The constants and three checks

Use the square carrier and scaled coordinates x_v=log(a_v√u_v/T^(1/4)) as in the bipartite proof. On bipartite components use spanning-tree sums and one anchor: determinant one. On a nonbipartite component use a spanning tree plus an edge closing an odd cycle: determinant two by peeling off leaves and computing the odd cycle determinant. Define J_i by integrating exp(−Σ x_v) over the nonnegative internal edge-sum cone in these independent coordinates, with a factor 1/2 in the nonbipartite case. The positive λ on S bounds all independent nonnegative sums by the exponential cost; the integrals are finite and rational. Each free anchor ranges over a length (log T)/2 and sees precisely the signed chamber after scaling. The square-carrier Riemann comparison and domination apply exactly as in the bipartite proof, now with no anchor on the pinned components. The weights Σ|h(u)|∏√u_v and their signed sum H are unchanged. Consequently the limiting shares and independent internal cones follow by the same dominated-convergence argument.

- A square plus one diagonal has only the square in S. The diagonal imposes one sign on its free variable, so the log remains and the constant is halved.
- Add the other diagonal and the support becomes the whole K₄. Its odd cycles pin the shift and remove the log. This recovers the structural distinction in the [direct chord calculation](https://github.com/eliottcassidy2000/math/blob/50a2b71a6071f65189a47ac1833741465bc1a6c8/research/hardy-powerful-parts-chords-and-complete-graph-tails.md).
- Connect a triangle to one endpoint of a disjoint edge by a single leftover edge. The degree-one endpoint forces the linking edge out of the fractional support. The triangle pins all three shares to 1/2 and the leftover edge halves the edge-component's free interval. The leading constant is H, versus 2H without that connection, at T^−5/4 log T.

The result concerns limiting density at fixed offsets, not a pointwise bound for Erdős #367 or #935.

## Replay

The code obtains S by enumerating covers consisting of disjoint edges and odd cycles. This suffices because an extreme fractional perfect matching is supported on just such components: a degree-one vertex forces an isolated unit edge, and otherwise independent incidence columns force each connected support component to be a cycle, which must be odd for independence. The replay checks a nonempty signed chamber in all 422 feasible simple graphs on two through five named vertices, out of 1,098 graphs examined.

```js
function perm(A){return A.length?A.flatMap((x,i)=>perm(A.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];}
function dimdata(n,edge){
 let G=Array.from({length:n},()=>Array(n).fill(false)),feasible=false;
 for(const p of perm([...Array(n).keys()])){
  if(p.some((j,i)=>j===i||!edge(i,j)))continue;
  let seen=new Set(),ok=true;
  for(let i=0;i<n;i++)if(!seen.has(i)){let q=i,len=0;do{seen.add(q);q=p[q];len++}while(q!==i);if(len!==2&&len%2===0)ok=false;}
  if(ok){feasible=true;for(let i=0;i<n;i++)G[i][p[i]]=G[p[i]][i]=true;}
 }
 if(!feasible)return null;
 const c=Array(n).fill(-1),sgn=Array(n).fill(0),bip=[];let g=0;
 for(let i=0;i<n;i++)if(c[i]<0){
  let Q=[i],ok=true;c[i]=g;sgn[i]=1;
  for(let h=0;h<Q.length;h++)for(let j=0;j<n;j++)if(G[Q[h]][j]){
   const v=Q[h];if(c[j]<0){c[j]=g;sgn[j]=-sgn[v];Q.push(j);}else if(sgn[j]===sgn[v])ok=false;
  }
  bip[g++]=ok;
 }
 const ids=bip.flatMap((yes,i)=>yes?[i]:[]);
 let pass=0;
 for(const P of perm(ids))for(let mask=0;mask<1<<ids.length;mask++){
  const z=bip.map(()=>0);P.forEach((x,i)=>z[x]=(i+1)*((mask>>i&1)?1:-1));
  const value=c.map((g,i)=>sgn[i]*z[g]);
  if(c.every((_,i)=>c.every((_,j)=>i>=j||!edge(i,j)||G[i][j]||value[i]+value[j]>0)))pass++;
 }
 if(!pass)throw Error("no open chamber");
 return [ids.length,pass];
}
let checks=0,yes=0;
for(let n=2;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<1<<E.length;m++){
  const edge=(a,b)=>a!==b&&Boolean(m>>E.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b))&1);
  if(dimdata(n,edge))yes++;checks++;
 }
}
console.log(checks,yes);
```
