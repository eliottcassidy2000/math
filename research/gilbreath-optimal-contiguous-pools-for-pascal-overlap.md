# Optimal staggered interval pools for Gilbreath overlap transport

**Exact for a specified pooling oracle, not a proof of Gilbreath.** A query returns the sum of the adjacent minima on any contiguous interval in one physical difference row. The minima are treated as independent registers for the lower bound. A physical array may allow fewer reads if its nonlinear consistency is used.

The [positive Pascal transport](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/gilbreath-positive-pascal-carry-cones.md) expresses the depth-N apex as its top binomial moment minus twice the weighted minima, with weights binom(r,j) in the row with r steps remaining. A pool [l,u] of minimum sites can equivalently be read from the original Gauss deficit on the cell interval [l,u+1]: subtract the two named endpoint heights, then divide by two. For modulus four on the apex the interval deficit and endpoints must be read mod four before division; for modulus eight they must be read mod eight. Pool counts below assume the minimum pool itself is one query and exclude separately reading endpoints.

## A graph formula for the optimal number of intervals

For one row with target weights w modulo M, write prefix variables P₀=0, Pᵢ₊₁−Pᵢ=mᵢ. The target has coefficient word c=(-w₀,w₀−w₁,…,w_last) in these prefix variables, including the anchor coefficient, so sum c=0. Querying a contiguous interval is a difference of two prefixes, hence one edge on the prefix labels.

The target is determined precisely when every connected component of the query graph has coefficient sum zero mod M. Indeed a difference assignment fixes prefix values in a component up to a common offset; conversely any component not containing P₀ can be translated independently, and total coefficient sum zero handles the anchored component. This criterion also applies on the all-zero branch of an adaptive algorithm on independent registers. If v prefix labels have nonzero coefficients and z is the maximum number of zero-sum groups into which they can be partitioned, the exact optimum is **v−z**. Each component with k nonzero coefficients needs at least k−1 edges even if it uses zero-coefficient labels. Conversely connect each zero-sum group by a tree. Its prefix differences suffice, and the tree supplies actual contiguous intervals, not arbitrary subset queries. Different physical rows have separate prefix graphs, so the costs add.

## At a power of two: mod 4 and mod 8

For apex mod four take M=2. Every nonzero coefficient is 1, so the cost is half the number of changes in the padded Lucas coefficient mask, i.e. the number of runs of ones. If r has t trailing ones, the submasks j of r occur in runs of length 2^t, giving 2^(popcount(r)−t) runs. For N=2^s, summing over 0≤r<N gives **(3^s+1)/2** optimal interval pools. The all-ones row contributes 1; grouping the other rows by t contributes 1+3+…+3^(s−1). For depth 64 this is **365 pools**, versus 729 individually eligible minima.

For apex mod eight take M=4. Let n₁,n₂,n₃ count the nonzero prefix residues. Form as many 1+3 pairs as possible, then as many 2+2 pairs as possible. An optimal partition can include these pairs: if the two elements are in separate groups, extracting them and pooling the two remainders does not reduce the number of groups; if they are together, splitting off the pair does not reduce it either. The remaining single odd residue groups in fours except that a leftover 2 must go with two odd entries. Writing e=n₂ mod 2 gives exactly
```
z = min(n₁,n₃) + floor(n₂/2) + e + (abs(n₁−n₃)−2e)/4.
```
This formula is unchanged if all coefficients are negated. Exact depths 1, 2, 4, 8, 16, 32, 64 give minimum counts 1, 2, 6, 19, 61, 196, 628; depth 64 had 1,134 eligible individual sites in the positive-Pascal read. No cancellation condition on neighboring prime gaps is assumed in these interval formulas.

```js
function cost(w,M){
  const a=[0,0,0,0];
  for(let i=0;i<=w.length;i++)a[((w[i]||0)-(w[i-1]||0)+4)%M]++;
  if(M===2)return a[1]/2;
  const e=a[2]%2;
  const z=Math.min(a[1],a[3])+Math.floor(a[2]/2)+e+(Math.abs(a[1]-a[3])-2*e)/4;
  return a[1]+a[2]+a[3]-z;
}
let w=[1],s4=0,s8=0,ans=[];
for(let n=1;n<=64;n++){
  s4+=cost(w,2);s8+=cost(w,4);
  if(!(n&(n-1)))ans.push([n,s4,s8]);
  w=[1,...w.slice(1).map((x,i)=>(x+w[i])%4),1];
}
if(JSON.stringify(ans)!=="[[1,1,1],[2,2,2],[4,5,6],[8,14,19],[16,41,61],[32,122,196],[64,365,628]]")throw Error(ans);
```

For a leading one, the next wall value remains one exactly when the adjacent half-gap entry belongs to {0,1}. The pooled residue decides that test when an independent lift bound identifies the entry, for instance an entry below the residue modulus. Without such a bound it retains the residue, not the full wall bit.
