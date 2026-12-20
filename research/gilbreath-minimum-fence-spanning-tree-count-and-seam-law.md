# Kirchhoff counts and named edge probabilities for the 61 optimal fences

[Euler's repair filtration](https://github.com/eliottcassidy2000/math/blob/54c893cb6dc7fb602e217102b68fc1753a06bb59/research/euler-gilbreath-minimum-fence-repair-filtration.md) gives minimum spanning cost 152 for the [61 optimal span-200 fences](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md). The number of spanning trees attaining this cost is exactly **6507746990230213245546399667322880**. Vertices and hence edges are named; no symmetry quotient is taken.

For each weight, contract all components connected at lower weight, retaining parallel edges and dropping loops. An optimal tree must span every connected component of this quotient at that weight: if it does not, add a missing same-weight edge joining two of its pieces and remove a heavier edge on the resulting cycle. Conversely, a choice of one spanning tree per quotient component at every weight gives a connected acyclic tree meeting every threshold bound. This is a bijection; choices are independent and uniform for a uniformly chosen optimal spanning tree.

| Weight | Quotient component sizes >1 | Kirchhoff factors in size order |
|---:|---|---|
| 2 | 3, 4, 10, 18, 24 | 1, 4, 64, 35846737920, 22799473113563136 |
| 3 | 2 | 6 |
| 4 | 2 | 4 |
| 6 | 2 | 36 |
| 8 | 2 | 1 |
| 10 | 2 | 6 |
| 13 | 2 | 6 |

The higher weights are two-component joins, so each named joining choice is uniform and independent of all other weights. In particular Euler's six final attachments occur with probability 1/6 each. The unique weight-eight join is forced.

The previous four-mark charts now give quantitative predictions for individual two-prime changes:

- **Full 24-chart:** every edge has probability **23/72**. Left and right permutations act transitively on edges, and each spanning tree uses 23 of the 72 total edges.
- **Restricted 18-chart:** 36 edges either move prime 67 or move mark 66 (never both in a *valid* move). Each appears with probability **239/630**. The nine other edges appear with probability **13/35**. The distinction is genuine even though the graph is regular. Counts for a particular edge come from contracting that edge in its quotient component: spanning trees containing it correspond to spanning trees of the resulting multigraph. The respective exact cofactors are 13599000576 and 13314502656. As a check, 36·239/630 + 9·13/35 = 17.

This transfers the named seam idea in the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): contract connectivity for the cost filtration, but keep parallel *named* joins for the tree law. The repair distribution does not say that an optimal progression ever contains the eleven protected primes.

## Exact replay

Append this to the [census replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) (uses its A, D, P). The determinant routine is fraction-free elimination on a reduced connected Laplacian, so its leading pivots are nonzero.

```js
function det(a){let b=1n;for(let k=0;k+1<a.length;k++){const v=a[k][k];if(v===0n)return 0n;for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/b;b=v;}return a.at(-1)?.at(-1)??1n;}
function tau(n,E){if(n<=1)return 1n;const L=Array.from({length:n},()=>Array(n).fill(0n));for(let [i,j] of E)if(i!==j){L[i][i]++;L[j][j]++;L[i][j]--;L[j][i]--;}return det(L.slice(0,-1).map(a=>a.slice(0,-1)));}
let roots=A.map((_,i)=>i);let edges=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)edges.push([i,j,D[i][j]]);
let out=[],prob={},total=1n;
for(let w=2;w<=13;w++){
 const H=edges.filter(([i,j,d])=>d===w&&roots[i]!==roots[j]);
 let adj=new Map;for(let [i,j] of H){let a=roots[i],b=roots[j];if(!adj.has(a))adj.set(a,new Set);if(!adj.has(b))adj.set(b,new Set);adj.get(a).add(b);adj.get(b).add(a);}
 let S=new Set(adj.keys());
 while(S.size){let q=[S.values().next().value]; S.delete(q[0]); for(let x of q)for(let y of adj.get(x))if(S.delete(y))q.push(y);
 const E=H.filter(([i])=>q.includes(roots[i])), F=E.map(([i,j])=>[q.indexOf(roots[i]),q.indexOf(roots[j])]), count=tau(q.length,F);total*=count;out.push([w,q.length,E.length,String(count)]);
 if(q.length===18||q.length===24){
 let cat={};
 for(let k=0;k<F.length;k++){
  let [u,v]=F[k];if(u>v)[u,v]=[v,u];const f=x=>(x===v?u:x>v?x-1:x);
  let t=String(tau(q.length-1,F.map(([a,b])=>[f(a),f(b)])));
  let [i,j]=E[k],changes=P.filter((p,h)=>A[i][h]!==A[j][h]), key=changes.includes(67)?'moves67':q.length===18&&changes.some(p=>(A[i][P.indexOf(p)]+66)%p===0)?'moves66':'other';
  (cat[key]??={})[t]=(cat[key][t]??0)+1;
 }prob[q.length]=cat;
 }
 for(let i=0;i<roots.length;i++)if(q.includes(roots[i]))roots[i]=q[0];
 }
}

if(total!==6507746990230213245546399667322880n)throw Error("tree count");
console.log(out,prob,String(total));
```
