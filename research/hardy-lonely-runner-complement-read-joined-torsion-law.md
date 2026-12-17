# A complementary read can create torsion in a joined runner mask

[The interval winding repair](https://github.com/eliottcassidy2000/math/blob/64f90b1ce39f8a45bb20c879b7bb455e5b71b752/research/gauss-crt-interval-dominant-band-smith-closed-form.md) adds the complement of one row, which adds the all-ones vector to the row lattice. For the [joined two-hit graph model](https://github.com/eliottcassidy2000/math/blob/07d5443da1d0c94ed6bacdfe57335b0a34d204d9/research/littlewood-lonely-runner-joined-crt-mask-first-two-torsion-directions.md), the same physical read has a different exact law: it can remove one parity obstruction, leave many in place, or create torsion from a free direction.

Let a 0/1 matrix have at most two hits per row. Its graph has a column for each vertex, an edge for each double hit, and a ground mark for each singleton. Discard grounded components. Each ungrounded bipartite component supplies a free generator; its coefficient in the all-ones class is the signed difference between its part sizes (an isolated vertex counts as 1). Each ungrounded nonbipartite component supplies an order-two generator; its coefficient is the parity of its number of vertices. Write f for the number of free generators, k for the number of order-two generators, g for the gcd of the absolute signed differences (zero for an all-zero or empty list), and t for the vector of component parities.

The original quotient is Z^f ⊕ (Z/2)^k. Adding a complementary read gives the following exact quotient:
- g=0: free rank f; the number of Z/2 components drops from k to k−1 exactly when t≠0, otherwise it remains k.
- g>0, with g odd or t=0: free rank f−1 and torsion Z/g ⊕ (Z/2)^k, omitting Z/1.
- g>0 even and t≠0: free rank f−1 and torsion Z/(2g) ⊕ (Z/2)^(k−1).

Proof: the new relation is precisely [1]=0. Indeed an existing row and its complement give 1 and generate the same enlargement as 1 alone. Propagation on a tree gives opposite signs across edges, with an odd cycle identifying +1 and −1 in the generator. In a grounded component even the generator vanishes. These facts compute the coordinates of [1]. Apply a unimodular gcd reduction on the free coordinates and a binary basis change on the torsion coordinates. For g odd, shifting the first free generator by t absorbs t. For g even and t nonzero, the cyclic 2-generator paired with the first free generator is identified with minus g times the latter; its order gives precisely 2g. Additional complementary reads do nothing.

## Physical examples

At denominator 56, threshold 1/16, speeds 1 and 9, the two ungrounded triangles both have odd size. The complementary read leaves one Z/2, not zero. The same conclusion leaves (7^k−1)/3−1 parity factors in the [arbitrarily-many joined triangles family](https://github.com/eliottcassidy2000/math/blob/07d5443da1d0c94ed6bacdfe57335b0a34d204d9/research/littlewood-lonely-runner-joined-crt-mask-first-two-torsion-directions.md).

At denominator **70**, speeds **1 and 13**, split into rows mod 10 and columns mod 7 at threshold 1/16. The nonzero rows are the singleton {0} and edges
```
14 24 13 45 23 46 35 36
```
where 14 means {1,4}. The nontrivial component is K_(2,4), with parts {3,4} and {1,2,5,6}. Before a complementary read the rank is 6 with only unit Smith factors. After it the rank rises to 7, but the new factor is 2. In particular no extra binary rank appeared. This is the first such example under the two-hit restriction, over all coprime CRT factorizations with both factors at least two and two unit speeds.

Exact minimum replay:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a, results=[];
for(let Q=2;Q<=70;Q++)for(let L=2;L<Q;L++)if(Q%L===0&&gcd(L,Q/L)===1){
 const P=Q/L;
 for(let s=1;s<=Q/2;s++)if(gcd(s,Q)===1){
  const R=Array.from({length:P},()=>[]);
  for(let z=0;z<Q;z++){let w=s*z%Q;if(16*Math.min(z,Q-z,w,Q-w)<Q)R[z%P].push(z%L);}
  if(R.some(row=>row.length>2))continue;
  const E=Array.from({length:L},()=>[]),ground=new Set;
  for(const [a,b] of R){if(a===undefined)continue;if(b===undefined)ground.add(a);else{E[a].push(b);E[b].push(a);}}
  const color=Array(L).fill(-1);
  let g=0,k=0;
  for(let a=0;a<L;a++)if(color[a]<0){
   const C=[a];color[a]=0;let t=0,odd=false,marked=false;
   for(const v of C){t+=1-2*color[v];marked||=ground.has(v);
    for(const w of E[v]){if(color[w]<0){color[w]=1-color[v];C.push(w);}else if(color[w]===color[v])odd=true;}}
   if(!marked){if(odd)k++;else g=gcd(g,Math.abs(t));}
  }
  if(k===0&&g>1)results.push([Q,P,L,s,g]);
 }
}
if(JSON.stringify(results)!=='[[70,10,7,13,2],[70,10,7,27,2]]')throw Error(JSON.stringify(results));
```

This distinction is not a rank claim about all runners. It explains why a one-row winding repair for a single circular interval cannot be carried over to Boolean unions without examining the named boundary lattice.
