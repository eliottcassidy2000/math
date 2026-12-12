# Rooted four-by-four determinants have factorial switching fibers

The [signed rooted four-cycle bank](https://github.com/eliottcassidy2000/math/commit/57ae9cfc9c5c5922d4672caf7569d4fda89bf0be) recovers every labeled switching class up to full reversal. What if one keeps just a principal determinant for each rooted quartet? This is a different readout, and the worst loss is exact.

Let S be a skew tournament sign matrix, fix root 0, and put m=n-1>=3. Switch so that 0 dominates the remaining vertices. The rooted principal Pfaffian on 0,i,j,k is S_ij-S_ik+S_jk (in that order). Its square is 9 if i,j,k form a directed triangle and 1 otherwise. Equivalently the three signed undirected four-loops on that quartet sum to -3 or 1, respectively. So the rooted determinant bank is just the labeled cyclic-triple hypergraph on m vertices. Undoing the root gauge is exactly vertex switching; full reversal goes to full reversal on the m remaining vertices. Thus divide the number of realizations of each hypergraph by two to count the requested classes.

## Sharp fibers

The all-1 report has m!/2 classes, from total orders. Every other report has at most (m-2)! classes, with equality just for:

1. One cyclic triple and no others.
2. All cyclic triples containing one fixed pair, with every third vertex allowed, and no other triples.

At m=3 these agree. Both are labeled models, not counts of abstract isomorphism types.

## Extension bound

Fix an orientation on r old vertices and prescribe all cyclic triples involving a new vertex v. The feasible out-neighbor sets of v are an inclusion chain: incomparable sets orient v oppositely relative to two old vertices i,j, making exactly one of the two resulting triples cyclic, regardless of the fixed direction of ij.

If there is already a fixed directed triangle T, then the chain has at most r-1 members. If the target has a cyclic triple using v and two vertices of T, those two coordinates are forced oppositely. There are r-2 free coordinates, so the chain has at most r-1 members. Otherwise v must see T uniformly: any mixed orientation creates a cyclic triangle across an edge of T. The three coordinates tied together count as one coordinate, giving the same r-1 bound. Start with the two orientations of a prescribed T, then multiply the at-most factors 2,3,...,m-2. Equality forces every induced subreport containing a triangle to attain its corresponding bound, because it may be used as the prefix.

## Equality classification

The exact labeled base check on five vertices below leaves only the ten single triples and ten full fixed-pair stars as nonempty extrema; on four vertices it leaves four and six, respectively.

For m>=6, fix a cyclic triple T. If any x outside T forms a cyclic triple with two members of T, then for each other y outside T, the induced board T+x+y is extremal. It cannot be a single triple, so it is a full fixed-pair star. The pair is forced to be the intersection of T with the second triple on T+x. Thus every remaining vertex closes a cycle with this fixed pair uv. They all have the same orientations to u,v once uv is fixed, so any further triples must lie entirely among the other vertices. Such a triple on three of them would make at least four cyclic triples on those vertices plus u,v, contradicting the five-vertex census. This gives case 2.

If no x attaches to two members of T, every outside vertex sees T uniformly. A triple involving one member of T and two outsiders would then force three such triples in the same five-board, plus T; impossible. If another triangle occurs wholly outside, its union with T has exactly two disjoint cyclic triples. Its realization count is eight, not 48, so it cannot be extremal on six vertices. To see the count, each triangle is a module, the two blocks have one uniform direction, and each triangle has two orientations. This leaves case 1.

In case 1 the triangle is a module and the quotient, of size m-2, is transitive; the count before reversal is 2(m-2)!. In case 2 the arc on the fixed pair forces the two incident directions to every other vertex; their remaining order is transitive, giving the same count.

More generally, the connected components of the cyclic-triple hypergraph, including isolated vertices, are exactly the tournament's strong components. An outside vertex sees each cyclic triangle uniformly or it creates a cyclic triple crossing the component, and orientations propagate along overlaps. The quotient has no cyclic triangle, hence is transitive. If the hypergraph has q components, its realization count equals q! times the product of the component realization counts. In particular, which components occur is observed, but their order is lost.

## Replay

Enumerates every labeled orientation through m=7; the m=5 base has a 1024-orientation replay. The nonempty maxima before dividing by two are 2,4,12,48,240 for m=3..7. At m=7 there are 35 single-triple and 21 fixed-pair extremal hypergraphs. At m=5 the scan gives ten extremizers of each kind, establishing the base used above.

```js
function scan(m){
 const bit=Array.from({length:m},()=>[]);let k=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)bit[i][j]=k++;
 const T=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)T.push([bit[i][j],bit[j][k],bit[i][k]]);
 const F=new Map(); const star=new Set(); for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){ const e=bit[i][j]; star.add(T.reduce((z,t,h)=>z+(t.includes(e)?2**h:0),0)); }
 for(let x=0;x<2**k;x++){let z=0;for(let h=0;h<T.length;h++){const [i,j,k]=T[h]; if(((x>>i^x>>j)&1)===0 && ((x>>i^x>>k)&1)===1)z+=2**h;}F.set(z,1+(F.get(z)||0));}
 const pop=x=>{let j=0;while(x){x=(BigInt(x)&(BigInt(x)-1n));;j++;}return j;};
 let max=0, winners={}, byTri={};for(const [z,c] of F) if(z){max=Math.max(max,c);const t=pop(z);byTri[t]=Math.max(c,byTri[t]||0);}
 for(const [z,c] of F)if(z&&c===max){const t=pop(z);if(t!==1&&!star.has(z))throw Error([m,z]);winners[t]=1+(winners[t]||0);}
 return [m,F.size,F.get(0),max,winners,byTri];
}
console.log([3,4,5,6,7].map(scan));
```
