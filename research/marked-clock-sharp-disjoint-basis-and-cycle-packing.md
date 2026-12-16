# Sharp packing of actual named bases and surviving winding cycles

This strengthens the [single surviving cycle theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/98d76ddcc8a90b25a3f932c04fb6dabe79021fb5/notes/heraclitus_marked_clock_sharp_slit_erasure_threshold.md) and the [mixed-erasure frontier at a balanced allocation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e7d254225ab54771cf9e3cee16cc5c5f50cf2663/notes/marked-clock-mixed-erasure-sharp-allocation.md) from existence to explicitly edge-disjoint certificates.

## I. Packing actual bases

In the uniform complete marked clock with M≥3 labels and q≥1 vertices per class, the largest number of edge-disjoint bases of actual named rows is

    floor((3q−1)/2).

Every packed basis is one forward monotone winding cycle plus attached trees. With no within-class edges, the exact packing number is q. For odd q every edge of the complete graph is used; for even q just one perfect matching per class is left unused. This is a finite comparison clock and not a theorem about an arithmetic gluing graph.

A spanning connected unicyclic subgraph whose cycle winds once is a basis: eliminate the reduced incidence coordinates along a spanning tree, then the single remaining fundamental winding row is ±M, which generates the winding factor of the congruence lattice. Conversely any basis uses Mq rows. There are Mq² cross edges and Mq(q−1)/2 within-class edges, giving both upper bounds by counting.

Index each class by q common names. Color each forward cross edge by the name of its source; color a has a cycle on name a and leaf attachments to all other vertices from the preceding class's root. This packs q bases and uses every cross edge, but no internal edges.

Put r=floor((q−1)/2). Prepare r disjoint Hamilton cycles C_j in the complete graph on q names (j=0,…,r−1), leaving one perfect matching if q is even. We need two pairs of name lists (x_j),(y_j), with each list injective, all omitting a special name *, and x_j y_j lying on C_j. The following explicit construction includes these lists:

- On 2r+1 names, let the names be * and Z/(2r), and take the standard cycles (*,j,j−1,j+1,j−2,j+2,…,j−(r−1),j+(r−1),j−r,*). Finite edges in a cycle have sums 2j−1 or 2j; these disjoint sums and the distinct edges at * give the edge partition. Take x_j=j, y_j=j−1.
- On 2r+2 names, insert an extra name in the antipodal ordinary edge of each such cycle. Each cycle has exactly one antipodal edge, the step of linear difference r in the zigzag; those r edges are distinct and use all 2r ordinary endpoints. Thus the added edges are all distinct. The unused edges are the original antipodal matching plus the edge between * and the extra name. For r≥2 the pairs (j,j−1) remain available. For r=1, choose either surviving ordinary/extra edge. The r=0 cases use no such cycles.

Use star/X/Y as three labels for choosing a root of the new basis j at a given clock class: they stand for *, x_j, y_j. For even M alternate star and X. For odd M alternate star and X on the first M−1 classes, and put Y in the last. Adjacent root assignments are either star against an injective list, or X against Y. In every seam the r newly chosen forward edges are therefore distinct; none are old root-loop edges (ends have different names).

For each destination class, give basis j its Hamilton cycle C_j in that class with the edge between the incoming and outgoing root names removed. If the seam was X→Y that removed edge is already on C_j. If it was a star seam, relabel the local Hamilton decomposition fixing * and sending one chosen neighbor of * in each C_j to the required distinct list entry. Those chosen neighbors are distinct since the cycles are edge-disjoint. This is one common permutation for the entire destination class. Hence the removed edges are distinct, too.

Transfer the cross edge a→b to the new basis. Its original basis color a loses only a leaf at name b in the destination class. Replace it in that original basis by the just-removed internal edge a–b, attached to the original root of name a. Even if several edges of the same original color are transferred, they attach different leaves. Each new basis now consists of its monotone unit cycle and one spanning path tree inside each class. This packs q+r actual bases with no edge reused. For nonuniform classes one can keep the resulting lower bound on the minimum class size q: first use q vertices per class, then attach each extra vertex to distinct core neighbors for the different bases (there are already 3q such neighbors). These attachments are all disjoint, though the uniform edge-count upper bound no longer applies.

## II. Exact guaranteed cycle multiplicity after mixed erasures

For any clock whose class sizes are q or q+1, put κ=q if there is a q,q seam, and κ=q+1 otherwise; take q to be the minimum size. With at most v<q deleted vertices and then at most e deleted surviving edges, the **worst-case maximum number of edge-disjoint monotone unit cycles** is exactly

    max(0, κ(q−v)−e).

If there is a q,q seam, use q selected vertices in each class. A proper 3-coloring of the clock chooses one of x, y, x+y mod q at each class, with x,y independently in Z/q. Neighbor pairs determine (x,y), so q² resulting cycles are edge-disjoint, and a vertex belongs to at most q of them.

If there is no q,q seam, take x=0,…,q−1 in every small class, and y or x+y mod (q+1) on alternating classes of each large run. Every seam still determines (x,y), now with y in Z/(q+1). There are q(q+1) cycles, at most q+1 through a vertex. These packs lose at most κv cycles to vertex erasures and at most e more to edge erasures. A minimum seam with all v removals on one q-side attains the upper bound: any monotone packing uses one surviving edge of that seam per cycle. The same formula therefore holds for packing arbitrary simple unit-winding cycles, which must also use that seam. In particular the mechanical balanced allocation is optimal not just for survival of one certificate but simultaneously for every guaranteed winding multiplicity in the cited mixed budgets (any other allocation has a seam upper bound no greater than this).

Named-basis packing and monotone-cycle packing are different: at q=4 a complete clock has five edge-disjoint full bases, but sixteen edge-disjoint monotone unit cycles. Keeping the positive cycling core separate from its zero-winding attachments is what makes the sharp full-basis packing possible.

## Replay

Checks 2,100 explicitly constructed named bases, for M=3,…,9 and q=1,…,20. It verifies no reused edge, connectedness, and unit integer winding by an independent potential computation.

```js
function test(M,q){
 const r=(q-1)>>1,f=2*r,star=f,ex=f+1,N=M*q, used=new Set();
 const ek=(a,b)=>a<b?a*N+b:b*N+a;
 const mod=(x,m)=>(x%m+m)%m;
 const H=[];
 for(let j=0;j<r;j++){
  let c=[star,j];for(let k=1;k<r;k++)c.push(mod(j-k,f),mod(j+k,f));c.push(mod(j-r,f));
  if(q%2===0){const k=c.findIndex((x,i)=>x<f&&c[(i+1)%q]<f&&mod(x-c[(i+1)%q],f)===r);if(k<0)throw Error('matching');c.splice(k+1,0,ex);}
  H.push(c);
 }
 const X=Array.from({length:r},(_,j)=>j),Y=Array.from({length:r},(_,j)=>q===4?ex:mod(j-1,f));
 const phase=Array.from({length:M},(_,i)=>M%2&&i===M-1?'Y':i%2?'X':'S');
 const root=(i,j)=>phase[i]==='S'?star:phase[i]==='X'?X[j]:Y[j];
 const bases=Array.from({length:q+r},()=>[]);
 const edge=(a,x,y)=>{const k=ek(x,y);if(used.has(k))throw Error(JSON.stringify({M,q,a,x,y}));used.add(k);bases[a].push([x,y]);};
 for(let i=0;i<M;i++){
  const to=(i+1)%M,stolen=new Set();
  for(let j=0;j<r;j++){const a=root(i,j),b=root(to,j);stolen.add(a*q+b);edge(q+j,i*q+a,to*q+b);edge(a,to*q+a,to*q+b);}
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(!stolen.has(a*q+b))edge(a,i*q+a,to*q+b);
  let perm=Array.from({length:q},(_,a)=>a);
  if(phase[i]==='S'||phase[to]==='S'){
   const Target=phase[i]==='S'?phase[to]:phase[i],v=Target==='X'?X:Y;
   const remain=perm.filter(a=>a!==star&&!v.includes(a));
   perm=perm.map(a=>a===star?star:a<r?v[a]:remain.shift());
  }
  for(let j=0;j<r;j++){
   const a=root(i,j),b=root(to,j),C=H[j].map(x=>perm[x]);
   let removed=0;
   for(let k=0;k<q;k++){const x=C[k],y=C[(k+1)%q];if((x===a&&y===b)||(x===b&&y===a))removed++;
    else edge(q+j,to*q+x,to*q+y);}
   if(removed!==1)throw Error(JSON.stringify({M,q,i,j,a,b,C}));
  }
 }
 for(const E of bases){
  if(E.length!==N)throw Error('size');
  const G=Array.from({length:N},()=>[]);
  for(const [a,b] of E){const u=mod(Math.floor(b/q)-Math.floor(a/q),M),d=u===0?0:u===1?1:u===M-1?-1:100;if(d===100)throw Error('step');G[a].push([b,d]);G[b].push([a,-d]);}
  const seen=new Map([[0,0]]),Q=[0];let g=0;
  for(let k=0;k<Q.length;k++){const a=Q[k];for(const [b,d] of G[a]){const v=seen.get(a)+d;if(!seen.has(b)){seen.set(b,v);Q.push(b);}else g=Math.max(g,Math.abs(v-seen.get(b)));}}
  if(Q.length!==N||g!==M)throw Error(JSON.stringify({M,q,g,n:Q.length,E}));
 }
 if(used.size!==(q+r)*N)throw Error('edge count');return bases.length;
}
let total=0;for(let M=3;M<=9;M++)for(let q=1;q<=20;q++)total+=test(M,q);
if(total!==2100)throw Error(total);
```
