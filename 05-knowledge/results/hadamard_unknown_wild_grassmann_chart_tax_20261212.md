# Unknown wild Grassmann charts: an exact residue-field tax

Work over R=Z/p^E. The hidden object L is a rank-r direct summand of R^(r+s); a primitive a reports the maximum d≤E such that a mod p^d belongs to the reduction of L. Let q=p^s and N_s=(q−1)/(p−1). [Shannon's known-chart result](https://github.com/eliottcassidy2000/math/commit/67aa8e03de361554affa32180c05e1b65eab9198) has adaptive cost Er(q−1). For an **unknown chart** the cost is between
```
Er(q−1)+s     and     Er(q−1)+N_s .
```
The upper bound is exact when E=1 (all ranks), when s=1 (all depths), and when r=1 (all depths). In the general multirank, multidepth case the difference is bounded independently of E. The exact E=1 answer for a hidden binary 2-plane in 4-space is 9, compared to 6 with a supplied transverse plane.

## Upper bound by row-echelon pivot discovery

Scan a basis, retaining pivots whose images in the residue quotient are independent. If j pivots are retained, test the next vector minus each of the p^j possible pivot combinations. Positive depth gives its j coordinates and proves that this vector is not a pivot; if all p^j depths are zero, it is the next pivot. Stop scanning once the s-th pivot is selected. Exactly p^j failed tests are needed for the j+1-st successful pivot, so their total is N_s. For a nonpivot encountered while scanning, the spent cost is at most p^(s−1)≤q−1 and its full first quotient digit is now known (future pivot coordinates are zero). Other nonpivots can obtain their first digit by q−1 equality tests. This gives r(q−1) for the first digits including all nonpivot scan costs. Once the physical complement is fixed by these s pivot vectors, lift the nonpivot coordinates digit by digit with q−1 queries per remaining digit. This executes the full upper bound without any initial choice of chart.

## At least s probes must pay only for chart discovery

Answer depth zero until the span U of query reductions has dimension s. Before this point every query is compatible with an arbitrary summand complementary to a fixed lift of any extension of U to dimension s. At the first dimension-s point fix the lift using the s actual independent queries. The entire graph chart complementary to this lift is still feasible: no earlier primitive probe in U can meet any of its summands modulo p. At least s probes have gone by with no restriction inside that chart. Apply Shannon's exact bound to what remains.

## Exact at depth one: the slices through the surviving summand

For E=1 use the adversary that answers negative whenever some surviving summand does not contain the queried point. Every positive reply is forced and excludes nothing. At the end, the negative probes cover every other summand by incidence but all miss the survivor L*. For each projective line lambda of V/L* let W_lambda be its inverse image, of dimension r+1. Every negative point belongs to exactly one such W (it lies outside L*), and cannot meet any summand entirely in another W. Thus the counts for the N_s slices add.

In each slice the hidden summands are its hyperplanes. Choose any negative probe point a in the slice (there must be one since the slice contains alternative hyperplanes). Restrict to the hyperplanes transverse to a, including L*. That chosen probe hits none of this chart, and the remaining probes must distinguish L* from every other hyperplane in the chart. View the transverse hyperplanes as linear maps F_p^r→F_p; avoiding L* turns the tested equalities into affine equations whose product is nonzero only at the surviving matrix. The singleton-indicator degree forces at least r(p−1) further points, exactly the [scalar final-digit argument](https://github.com/eliottcassidy2000/math/commit/7f59837782cf63e088842e5e15557c0bb395d4f9). Thus the slice needs 1+r(p−1), and summing gives N_s+r(q−1). This uses the output quotient as a partition of negative probes, not a claim that unknown relation rows are independent.

For s=1 the general bounds coincide. For r=1, primitive projective lines are a rooted reduction tree: the root has (p^(s+1)−1)/(p−1) children and later nodes have q. A wrong guess at a child excludes only that child and gives no further answer in the eventual child. An adversary places the target in the last child at every step. The exact cost is root fanout minus one plus (E−1)(q−1), attaining the upper bound.

## Independent depth-one replay

Literal minimax over incidence queries on all binary subspaces in the five small cases below gives 6,3,14,9,4 respectively, including 19,604 continuation states for the 35 two-planes of 4-space.

```js
function verify(m,r){
 const n=1<<m, target=1<<r, planes=new Set(), stack=[[1n,1]];
 for(let j=0;j<r;j++){
  const add=[];
  for(const [S,k] of stack)for(let i=k;i<n;i++){
   if((S>>BigInt(i))&1n)continue;
   let R=S;for(let x=0;x<n;x++)if((S>>BigInt(x))&1n)R|=1n<<BigInt(x^i);
   add.push([R,i+1]);if(j===r-1)planes.add(R);
  }
  stack.splice(0,stack.length,...add);
 }
 const P=[...planes], vals=Array.from({length:n-1},(_,i)=>P.reduce((a,z,j)=>a|(((z>>BigInt(i+1))&1n)<<BigInt(j)),0n)),memo=new Map();
 function solve(S){
  if(!(S&(S-1n)))return 0;
  if(memo.has(S))return memo.get(S);
  let best=1e9;
  for(const v of vals){const T=S&v;if(!T||T===S)continue;best=Math.min(best,1+Math.max(solve(T),solve(S^T)));}
  memo.set(S,best);return best;
 }
 return {m,r,planes:P.length,optimal:solve((1n<<BigInt(P.length))-1n),states:memo.size};
}
for(const [m,r] of [[3,1],[3,2],[4,1],[4,2],[4,3]])console.log(verify(m,r));
```
