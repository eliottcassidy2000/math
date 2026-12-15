# Orient Ferrers rows after deciding their relative words

The [ten-label positive packing test](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md) needs to assign sheet totals as well as physical visits. The deck choice can be factored out completely: first check the stock with named **relative** row labels, then run a one-variable interval. The analogous four-sheet problem has a sharp parity-tetrahedron exception, even though the three-sheet orientation has no such obstruction beyond the explicit parity checks. The four-sheet statement is a model generalization, not a fourth coordinate sheet asserted on the sextic.

## Exact three-sheet orientation and count

For r=(a,b) in {0,1}², let n_r be the number of rows of that relative type. The canonical orientation is (0,a,b); let t_r be the number that use its complementary orientation (1,1−a,1−b). Given positive sheet totals (s0,s1,s2), set

    U=(s0+n_10+n_11−s1)/2,
    V=(s0+n_01+n_11−s2)/2.

If either is not integral, reject. Otherwise x=t_11, t_10=U−x, t_01=V−x, and t_00=s0−U−V+x. Their capacity bounds are exactly

    max(0,U−n_10,V−n_01,U+V−s0) <= x
    x <= min(n_11,U,V,n_00+U+V−s0).

There is no integer gap because the endpoints are integers. For named rows, summing the product of the four binomial coefficients binom(n_r,t_r) over that range gives the exact orientation count. This step never reads, moves, or rebalances the node stocks. A packing recursion can retain counts of relative types and check the desired sheet totals only at the end, instead of branching whenever a row is given its deck choice.

## Four sheets: precisely one kind of fractional hole

For four sheets, r is in the Boolean cube {0,1}³ and the deck-count constraints are bounded integer equations on the columns v_r=(1,r). The right-hand side is integral after the three parity checks analogous to U,V. Each capacity 0<=t_r<=n_r is integral. The following criterion is sharp:

- If the positive capacities are not supported on exactly one whole parity tetrahedron, a fractionally feasible integral right-hand side is integrally feasible.
- If the support is exactly one whole parity tetrahedron, the solution is unique; it is integral iff the sum of the three relative marginals has parity equal to the tetrahedron's parity times s0.

To see this, take a vertex of the fractional box section. The non-bound coordinates have independent columns. Extend their columns to a basis of the full eight-column matrix, allowing columns at bounds (including zero capacity) in that basis. Cramer's rule gives integer values unless the basis has determinant 2 in absolute value. The only two such bases are exactly the two parity tetrahedra. In a nonintegral case all **four** basis variables are half-integers: modulo two, the tetrahedron columns have exactly their all-ones dependence, so the nonintegral residues are all 1/2. Consequently their capacities are positive and each has at least 1/2 slack to both bounds. Any opposite-parity vertex has tetrahedral barycentric coordinates consisting of one −1/2 and three +1/2. If it has positive capacity, it is at an integral bound in the vertex solution, and moving it by one toward the interior allows a compensating ±1/2 adjustment in all four basis variables. This repairs integrality without changing any right-hand-side coordinate. The basis census and barycentric assertion are verified below. When there is no opposite capacity the parity tetrahedron has index 2 and the displayed parity is exactly its index-two constraint.

Example: take one row of each relative type 000,110,101,011 and request all four sheet totals 2. The target has s0=2 and three relative marginals (1,1,1). Taking each flip variable 1/2 is feasible, but any integral pair is impossible (the two chosen bit words would need to be complements). This is the hidden parity tetrahedron as a literal positive packing obstruction. After doubling capacities and totals, taking each flip variable 1 works. Allowing even one opposite type of positive capacity is enough to remove fractional holes whenever the new request is fractionally feasible. This complements the [fixed-word node packing](https://github.com/eliottcassidy2000/math/blob/0b8874a72b8ebfcccb9907263542bc3ddacea88b/research/determinant-cover-fixed-word-packing-saturation.md), which addresses node capacity with orientation words already prescribed.

## Exact small replay

```js
const v=Array.from({length:8},(_,i)=>[1,i&1,(i>>1)&1,(i>>2)&1]);
const det=A=>A.length===1?A[0][0]:A[0].reduce((n,z,i)=>n+(-1)**i*z*det(A.slice(1).map(row=>row.filter((_,j)=>i!==j))),0);
let bases=0,bad=0,opposite=0;
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)
for(let c=b+1;c<8;c++)for(let d=c+1;d<8;d++){
 const I=[a,b,c,d],B=I.map(i=>v[i]),D=det(B);
 if(!D)continue;bases++;
 if(Math.abs(D)===1)continue;bad++;
 if(Math.abs(D)!==2||!I.every(i=>((v[i][1]+v[i][2]+v[i][3])%2)===((v[a][1]+v[a][2]+v[a][3])%2)))throw Error(I);
 for(let i=0;i<8;i++)if(!I.includes(i)){
  const W=B.map((_,j)=>det(B.map((row,k)=>j===k?v[i]:row))/D).sort((x,y)=>x-y);
  if(String(W)!=="-0.5,0.5,0.5,0.5")throw Error([I,i,W]);opposite++;
 }
}
if(bad!==2||opposite!==8)throw Error([bases,bad,opposite]);
console.log({bases,bad,opposite});
```
