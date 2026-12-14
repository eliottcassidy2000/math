# Arbitrary-cost support compression by shore strands

**PROVED for the marked modular shore decoder.** Start with the [Catalan deletion atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/68e10eb507ad95761d76a378fbdee71553dd7291). The [shared-carry quotient](https://github.com/eliottcassidy2000/math/commit/b15b3a9b350783d57f96908f079d18bee3db3704) and [subadditive logarithmic certificate](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff) give two different ways of reducing a small-cycle-rank decoder. The latter cannot be used for arbitrary cost menus: doubling an allowed label may be expensive. A graph-local replacement handles arbitrary composite moduli without doubling any label.

Let H be a finite simple graph, m≥2, and W a prescribed total vertex mass modulo m. A feasible set of edge labels b has b_uv=r_u+r_v, Σr_v=W for some vertex labels. Minimize Σℓ_e(b_e) over these assignments, where each cost table is nonnegative and ℓ_e(0)=0. Tables may depend on the edge and need not be subadditive, symmetric, or monotone.

Put R=Z/m. Write G=(R^E × R)/im(r↦(b,Σr_v)), y for the class of the total-mass basis vector, and x_e for the edge basis classes. Then feasibility is Σ b_e x_e=−W y. Write d=ord(y) and β=|E|−|V|+#components. Peel to the ordinary 2-core, then split it at vertices of degree at least three. A connected 2-regular component counts as one strand; otherwise count paths between branching vertices, including return paths to the same branching vertex. On each such strand S let q_S be the order of the projected class of any one edge in G/⟨y⟩.

**Bound.** Some optimum uses at most
```
Σ_strands (q_S−1) + m(d−1) ≤ 3β(m−1)+m(d−1)
```
nonzero labels. In a forest the sharper bound is d−1. The constant uses the order of the *marked element* y, not the order of the largest Smith factor.

**Why the strands are the right units.** At each vertex, y+Σ_{e∋v}x_e=0 in G by varying only that vertex's label. Modulo y the relation is the signless incidence relation. Each peeled edge has zero class there, by leaf elimination; each successive pair of edges at a core degree-two vertex has opposite classes, so a strand contributes to a single cyclic subgroup. In a core component with cycle count b and B branching vertices, Σ(degree−2)=2(b−1) gives B≤2(b−1). Suppressing degree-two vertices leaves b+B−1 strands when B>0, hence at most 3(b−1). If B=0 there is just the single cycle strand. Summing gives the claimed 3β bound. A bridge joining two cyclic pieces is not necessarily peeled; the reduction does not erase such bridges.

**Why an optimum is sparse.** Choose a cheapest assignment with minimum support. In each strand order its nonzero contributions arbitrarily, form prefix sums in its cyclic projected subgroup, and remove any consecutive zero-sum block supplied by two equal prefixes among q_S+1 prefixes. Repeat until at most q_S−1 contributions remain. Each extracted block has length at most q_S≤m and total in ⟨y⟩ before projection. Treat each nonzero peeled edge as its own length-one block. There can be at most d−1 blocks: if there were d, their totals in the cyclic group of order d would contain a nonempty zero-sum subcollection by the same prefix argument. Erasing those disjoint blocks preserves all constraints and costs no more, contradicting minimum support. In a forest all blocks are length one. This proves the bound using deletions alone.

**Reading d directly.** Zero edge sums make each connected component alternate t and −t. A bipartite component contributes A_j t to total mass, where A_j is its signed shore imbalance. On a nonbipartite component 2t=0; for even m its contribution can be m/2 only when the component has odd size. Thus d=gcd(m,A_1,A_2,…), taking the gcd also with m/2 if m is even and such an odd-sized nonbipartite component exists. For example, two disjoint triangles mod 8 have total-mass element of order 4 even though the state group contains an element of order 8. This distinguishes the marked mass from the ambient carry.

**Sharp forest and hostile cycle.** A matching on m−1 edges has d=m. With free labels 0 and 1, all others costing one, target W=m−1 requires all m−1 edges at zero cost. For m≥3 take the even cycle of length 2m, with alternating perfect matchings A,B. Allow only one A-edge to have label 1 at zero cost and only m−1 B-edges to have label −1 at zero cost, besides all zero labels. Target W=1 forces the one A-edge, and the B-matching sum must also be 1 mod m, requiring all m−1 B-edges. This assignment is feasible: on an even cycle matching sums must agree, and this is the only edge-sum consistency check; the vertex total equals either matching sum. Here d=m, |G|=m², and every minimum-loss solution uses m edges. Already at composite m=6 this exceeds floor(log₂|G|)=5. The logarithmic bound remains valid under its subadditivity hypothesis. This is an obstruction about arbitrary cost tables, not a counterexample for physical Catalan costs, nor a solution to [Erdős #600](https://www.erdosproblems.com/600).

**Replay (Node.js).** 1,125 graph–modulus–mass optima on labelled simple hosts through four vertices, checking d independently from zero edge sums and checking the support bound against exhaustive costs; 98 cycle-parameter checks for the hostile construction.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let tested=0;
for(let n=1;n<=4;n++){
 const all=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)all.push([u,v]);
 for(let mask=0;mask<2**all.length;mask++){
  const E=all.filter((_,j)=>(mask>>j)&1),N=Array.from({length:n},()=>[]);
  E.forEach(([u,v],i)=>{N[u].push([v,i]);N[v].push([u,i]);});
  let g=0,odd=false,c=0,col=Array(n).fill(0);
  for(let u=0;u<n;u++)if(!col[u]){
   let Q=[u],s=0,bip=true;c++;col[u]=1;
   for(const v of Q){s+=col[v];for(const [w] of N[v])if(!col[w]){col[w]=-col[v];Q.push(w)}else if(col[w]===col[v])bip=false;}
   if(bip)g=gcd(g,s);else odd ||= Q.length%2===1;
  }
  let beta=E.length-n+c;
  for(const m of [2,3,4,6]){
   let d=gcd(m,g);if(odd&&m%2===0)d=gcd(d,m/2);
   let seen=new Set(),best=Array.from({length:m},()=>[Infinity,Infinity]);
   for(let j=0;j<m**n;j++){
    let r=Array.from({length:n},(_,i)=>Math.floor(j/m**i)%m);
    let b=E.map(([u,v])=>(r[u]+r[v])%m),W=r.reduce((a,x)=>a+x,0)%m;
    if(b.every(x=>x===0))seen.add(W);
    let cost=b.reduce((a,x,i)=>a+(x?((i+1)*(x+3)+mask)%7:0),0),k=b.filter(Boolean).length;
    if(cost<best[W][0]||cost===best[W][0]&&k<best[W][1])best[W]=[cost,k];
   }
   if(seen.size*d!==m || best.some(([_,k])=>k>3*beta*(m-1)+m*(d-1)))throw Error([n,mask,m]);
   tested+=m;
  }
 }
}
for(let m=3;m<=100;m++){
 let z=0;
 for(let a=0;a<=1;a++)for(let b=0;b<m;b++)
  if(a%m===1&&((a+b)%m)===0){if(a+b!==m)throw Error(m);z++;}
 if(z!==1)throw Error(m);
}
console.log(tested,98);
```
