# Three isolated vertices: K₂,₇ needs exactly eight affine repairs

Extend the [two-isolated-vertices simplex-product packing theorem](https://github.com/eliottcassidy2000/math/blob/08aafbf953d70e92f58d40c587b8922c2ed78155/research/hardy-simplex-product-two-isolated-vertices-binary-packing.md) to the next deletion threshold. Keep the old product columns of K_(m,n), with n>3m, and require the full integer bank to survive 3m arbitrary labeled deletions. **For K₂,₇ the minimum is eight new affine columns**, giving 22 total columns of rank eight and margin seven. This is optimal for repairs of the specified product, not for all rank-eight banks.

## Three-cut dictionary

Deleting ≤3m old edges leaves all left vertices in the same component: a cut separating them costs at least one edge per right vertex, hence at least n. The other components are precisely isolated right vertices. Isolating k of them costs km, so at most 3−k groups of m further deletions can hit repairs. In the quotient by a spanning tree of the main component the remaining coordinates are the isolated right vertices.

Thus necessary binary conditions on the right barycentric row masks of the repair matrix are:
* each row has weight at least 2m+1;
* every two rows have distance at least m+1;
* every three rows are linearly independent;
* each column has odd support, since its integral barycentric sum is one.

The first two conditions, together with unit signs at active sites, are already sufficient for the one- and two-isolate cases: each retained row stays nonzero and each pair stays distinct when the corresponding ≤2m or ≤m repair columns are deleted, and a symmetric-difference column gives a unit 2-by-2 pivot together with an active column of the other row. At three isolates, no repairs can be deleted. It suffices to require a unit 3-by-3 minor for each triple of signed rows. This yields a full unit basis by adjoining the spanning tree. Binary independence alone does **not** justify using arbitrary column signs here: the local signed matrix with rows (1,1,0),(1,−1,1),(0,1,1) has odd determinant of magnitude 3.

## K₂,₇: lower bound and signed attaining bank

At seven repair columns each row would have at most two zero sites, and those zero sets would have pairwise distance at least three. An empty set cannot coexist with any other. At most one singleton can participate, and any two pairs must be disjoint. Thus at most four such rows exist, fewer than seven. Any solution with fewer columns could be enlarged to seven by adjoining more affine columns, so the lower bound is eight.

For eight repairs, use this signed right-barycentric matrix; take the same arbitrary left barycentric vertex in every repair:
```
 1 -1  1 -1  1  0  0  0
 1  1  1  0  0 -1 -1  0
-1  0  0  1  1  1  1  0
 0 -1 -1  1 -1  1 -1  0
 0  1 -1 -1  0 -1  0 -1
 0  1  0  1 -1  0  1  1
 0  0  1  0  1  1  1  1
```
All columns sum to one. The binary row masks are 31,103,121,126,174,218,244; their minimum weight is five and minimum pair distance is three. Every triple of these seven signed rows has a unit minor among the eight columns. Thus the bank survives all six deletions over the integers, not only in the binary reduction. This concrete signing cannot come from a single global sign per right vertex on these masks: the optional replay checks all 128 row signings. The signs tied to individual entries allow a lift missed by that simpler sufficient criterion.

```js
const X=[[1,-1,1,-1,1,0,0,0],[1,1,1,0,0,-1,-1,0],[-1,0,0,1,1,1,1,0],[0,-1,-1,1,-1,1,-1,0],[0,1,-1,-1,0,-1,0,-1],[0,1,0,1,-1,0,1,1],[0,0,1,0,1,1,1,1]];
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const B=X.map(row=>row.reduce((s,x,j)=>s+(x!==0?1<<j:0),0));
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
let triples=0;
for(let i=0;i<7;i++){
 if(pop(B[i])<5)throw Error("weight");
 for(let j=i+1;j<7;j++){
  if(pop(B[i]^B[j])<3)throw Error("distance");
  for(let k=j+1;k<7;k++){
   let good=false;
   for(let u=0;u<8;u++)for(let v=u+1;v<8;v++)for(let w=v+1;w<8;w++)
    if(Math.abs(det(...[i,j,k].map(i=>[X[i][u],X[i][v],X[i][w]])))===1)good=true;
   if(!good)throw Error([i,j,k]);triples++;
  }
 }
}
if(triples!==35||X[0].some((_,j)=>X.reduce((s,row)=>s+row[j],0)!==1))throw Error("bank");
for(let h=0;h<128;h++)
 if(X[0].every((_,j)=>X.reduce((s,row,i)=>s+(row[j]?(h>>i&1?-1:1):0),0)===1))
   throw Error("unexpected global signing");
```

The calculation isolates exactly where a binary incidence test needs extra integral information. It concerns the finite affine comparison bank, not a global height estimate or a Frobenius comparison.
