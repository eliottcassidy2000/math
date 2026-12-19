# A Catalan factor for consecutive runs of large powerful windows

Fix window length k≥2 and m≥2. In the natural-density model for site-wise powerful parts, condition on the m disjoint aligned windows starting at 0,k,…,(m−1)k all exceeding T. The probability that **every** intermediate shifted window also exceeds T tends, as T→∞, to

    P_(m,k) = ∏_(i=0)^(m−1) [(k−1)! i!/(k−1+i)!].

For two aligned windows the factor is 1/k: of the pairs of extreme disjoint triples, asymptotically **one third** also clear the two intervening triples. For three aligned triples, the factor is **1/18**. These are conditional natural-density limits, not assertions about maximal individual products for Erdős #367/#935.

## From square carriers to independent allocations

Use the sitewise signed extraction from [Weil's uniform simplex theorem](https://github.com/eliottcassidy2000/math/blob/e489052ccd16ac9a603b34ed3229e8c22c45e16e/research/weil-erdos367-935-powerful-window-conditional-simplex.md) on the mk offsets at once. The correction h(r_1,…,r_mk) has Σ|h(r)|(∏r_i)^z₀<∞ for some z₀>1/2. For a fixed correction term the m aligned exceedance tests use disjoint carriers, so their log allocations separately converge to independent uniform points on the (k−1)-simplex. The log shifts from fixed r_i disappear. The product of the m uniform single-block bounds dominates any bounded joint test by a constant times (∏r_i)^1/2 after normalization. Dominated convergence therefore gives the same independent simplex allocations under the arithmetic conditional law. The remaining scalar is positive by the Euler product argument for the [disjoint pair tail](https://github.com/eliottcassidy2000/math/blob/dc3daf0acda6479ee4d8f9d33660e29592c17afe/research/littlewood-erdos367-935-overlapping-powerful-window-joint-tail.md), now with m independent carrier blocks.

Let X_i be the ith log-allocation vector, and P_i(j) its first j coordinates summed. A window shifted right by j from block i has limiting log weight 1−P_i(j)+P_(i+1)(j). Thus all shifted windows pass precisely when P_i(j)≤P_(i+1)(j) for every i and j=1,…,k−1. The equality boundaries have limiting probability zero, so the original weak inequalities transfer.

## The tableau fraction

A uniform simplex vector has the same partial sums as the ordered values of k−1 independent uniform [0,1] samples. Label the samples by their aligned block. With r=k−1, their merged order is therefore a uniformly random word containing r copies of each of m labels. The crossing conditions say that at every prefix the count of label 1 is at least that of label 2, and so on: otherwise a jth arrival in some block beats the corresponding jth arrival from its predecessor. The valid words are the standard Young tableaux of the m-by-r rectangle, via recording the row of each increasing entry. The hook-length formula divided by the multinomial count yields

    P_(m,k) = (r!)^m / ∏_(i=0)^(m−1) ∏_(j=0)^(r−1)(1+i+j).

For m=2 this is the elementary Catalan/central-binomial ratio. The staircase now measures overlap coordination of extreme integer windows, not merely a coincidence of total counts.

## Small exact ballot replay

```js
const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x};
function count(m,r){
 const memo=new Map();
 function go(a){
  if(a.every(x=>x===r))return 1n;
  const key=a.join(",");if(memo.has(key))return memo.get(key);
  let c=0n;
  for(let i=0;i<m;i++)if(a[i]<r&&(!i||a[i]<a[i-1])){
   a[i]++;c+=go(a);a[i]--;
  }
  memo.set(key,c);return c;
 }
 return go(Array(m).fill(0));
}
let checks=0;
for(let m=1;m<=7;m++)for(let r=1;r<=8;r++){
 let h=1n;for(let i=0;i<m;i++)for(let j=0;j<r;j++)h*=BigInt(i+j+1);
 if(h*count(m,r)!==fact(m*r))throw Error([m,r]);checks++;
}
console.log({checks,twoTriple:count(2,2).toString()+"/6",threeTriple:count(3,2).toString()+"/90"});
```
