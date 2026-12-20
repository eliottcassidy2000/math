# The restricted four-mark fence chart is a doubled rook graph

The 18-state bank in the [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) is a bank of permutations with one forbidden cell, 67→66. The [edge marginals](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) distinguish two kinds of movement. Here is the **full joint law** of their counts, by a geometric diagonalization rather than interpolation.

## The chart

Name the column carrying offset 66 (three possibilities), the offset carried by prime 67 (three possibilities), and the sign of the permutation (two possibilities). Given the first two coordinates, two assignments remain, interchanged by swapping the other two columns. These three coordinates label the states bijectively.

- A swap moving prime 67 changes the second coordinate to either other value (weight x).
- A swap moving offset 66 changes the first coordinate to either other value (weight y).
- The remaining swap changes neither (weight z).
- Every swap negates the sign, and moving both marks in one swap is forbidden.

Thus the adjacency between the two sign sheets is exactly `B=zI+x(I⊗A)+y(A⊗I)`, with A the adjacency of K3. The two sheets keep the permutation parity bit that the 3×3 rook board forgets. It is the bipartite double cover of the rook graph with its diagonal included, not two independent copies.

## Tree law

Set `d=2x+2y+z`. The weighted Laplacian is `[[dI,-B],[-B,dI]]`. On the tensor basis from K3 eigenvalues 2 (multiplicity 1) and −1 (multiplicity 2), its eigenvalues are `d±(z+xα+yβ)`. Kirchhoff divides the product of the 17 nonzero eigenvalues by 18. In particular the uniform spanning-tree probability generating function, in variables x,y,z, is exactly

```
x² y² · ((2x+2y+z)/5)
      · ((x+4y+2z)/7)² · ((4x+y+2z)/7)²
      · ((x+y)/2)⁴ · ((x+y+2z)/4)⁴ .
```

Thus the **counts of move types** have an independent categorical-sum representation: two x and two y are mandatory, followed by one draw from the first linear factor, two each from the next two, and four each from the last two. This is not independence for the underlying named edges. For example the number of z moves is independently distributed as
`Bernoulli(1/5)+Binomial(4,2/7)+Binomial(4,1/2)`, so it is never above nine and has probability **125/9604** of being zero.

The [high-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) stays independent of this chart by the Kruskal factorization. This is a finite repair law, not prime adjacency. The type projection keeps the same named sign extension highlighted by the [structural atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); the two-dimensional base is enough once the sheet swap is carried.

## Independent determinant check

```js
function tree(x,y,z){
  x=BigInt(x);y=BigInt(y);z=BigInt(z);
  const A=[];
  function p(a){if(a.length===4){if(a[3]!==0)A.push(a);return;}
    for(let j=0;j<4;j++)if(!a.includes(j))p([...a,j]);}
  p([]);
  const L=Array.from({length:18},()=>Array(18).fill(0n));
  for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){
    if(A[i].filter((v,k)=>v!==A[j][k]).length!==2)continue;
    let w=A[i][3]!==A[j][3]?x:A[i].indexOf(0)!==A[j].indexOf(0)?y:z;
    L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;
  }
  let B=L.slice(0,-1).map(a=>a.slice(0,-1)), prev=1n;
  for(let k=0;k<16;k++){const v=B[k][k];
    for(let i=k+1;i<17;i++)for(let j=k+1;j<17;j++) B[i][j]=(v*B[i][j]-B[i][k]*B[k][j])/prev;
    prev=v;}
  return B[16][16];
}
for(let x=1n;x<=4n;x++)for(let y=1n;y<=4n;y++)for(let z=0n;z<=4n;z++){
 const n=(2n*x+2n*y+z)*(3n*x)**2n*(3n*y)**2n*(x+4n*y+2n*z)**2n*(4n*x+y+2n*z)**2n*(3n*(x+y))**4n*(x+y+2n*z)**4n;
 if(9n*tree(x,y,z)!==n)throw Error("Kirchhoff check");
}
```
