# Count the union of trimmed terminal cylinders

The [first-low trimmed window bound](https://github.com/eliottcassidy2000/math/blob/340ff2cb9da95d75ea1850c780b958c692cede42/research/riemann-collatz-first-low-trimmed-window-quadrillion-quota.md) adds the capacities from all possible trim lengths, producing a valid upper bound. There is an exact improvement before rounding any counts: keep the terminal site as a common mark across *all* trim lengths and count the union.

For a cyclic window of fixed length r the untrimmed terminal determines the untrimmed start on the hypothetical cycle, independently of the first-low index. A retained window with j initial high sites has a residual path of r−j steps starting in [m,2m) and at most d−j further high sites. Every terminal from a retained window belongs to the union of these candidate sets over 0≤j≤d. Distinct good windows on a primitive cycle have distinct terminals. Thus the union is a valid population ceiling and its deficit from the sum can be charged without assuming that an arbitrary integer has a unique predecessor.

## Exact compressed union

A residual word of length t with H halvings and carry C ends at (3^t x+C)/2^H. Its allowed low starts form one interval intersected with one odd residue class modulo 2^{H+1}; the endpoint conditions at each prescribed low/high position are affine inequalities in the same x. The seed divisible by 3 is excluded by splitting the cylinder into two classes modulo 3·2^{H+1}. In terminal coordinates these are two residue classes modulo 2·3^{t+1}, clipped to their corresponding terminal intervals.

Split the terminal line at all these interval endpoints, working with half-open intervals of integers. On each resulting interval, all surviving residue classes have moduli among 2·3^h, so any two are either disjoint or one contains the other. Keep only the distinct inclusion-maximal classes and sum their arithmetic progression counts in the interval. This gives the exact union, without enumerating huge terminal integers or treating the trim length as part of the integer's identity. The same observation applies to any fixed finite bank of phase cylinders that share a terminal mark.

## Small exact replay

At m=200001, r=8, d=3 the separate trim capacities sum to **1838** actual terminals, while their union has **1328**. Here is a direct check of that loss, independent of the interval compiler:
```js
const m=200001,r=8,d=3; const all=new Set(); let sum=0;
for(let j=0;j<=d;j++){
 const here=new Set();
 for(let x=m+(1-m%2);x<2*m;x+=2){
  if(!(x%3))continue;
  let n=x,high=0;
  for(let i=0;i<r-j;i++){
   n=3*n+1;while(!(n%2))n/=2;
   if(n<m||((n>=2*m)&&(++high>d-j))){n=0;break;}
  }
  if(n)here.add(n);
 }
 sum+=here.size;for(const n of here)all.add(n);
}
if(sum!==1838||all.size!==1328)throw Error('terminal union');
```
This demonstrates an actual compression of the candidate terminals at one base, not yet a new period-wide numerical bound.
