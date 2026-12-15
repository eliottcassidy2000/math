# Count accidental Gilbreath comparison forms without counting entire chambers

The [coarse mesh sieve](https://github.com/eliottcassidy2000/math/commit/df03f21e4ead5e7c744957e0863e4c4222af4a01) fixes the fold depth before taking a union over nonzero forms. Here is an explicit depth-dependent bound on the size of that union. It does not make the analytic sieve constants uniform in depth.

Let M_0={(1)}. From a=(a_0,…,a_t)∈M_t, form M_(t+1) by adjoining the ends a_0,a_t and placing between them, independently for each neighboring pair a,b, either a+b or |a−b|. Deduplicate the resulting nonnegative vectors. Then M_t is exactly the set of magnitude vectors of formal coefficient stencils for a single depth-t fold cell on strict real chambers. To prove it, propagate that cell's coefficient form *backward*, from a child row to its parent. Multiplication of the coefficients by the named comparison signs is diagonal. Subtracting neighboring signed coefficients produces the claimed pair rule. The nonzero supports on a path have no cycles, so their edge sign-products can be specified independently. Any layer's signs are realizable jointly with the other layers: start with a positive terminal row, integrate each layer using the specified adjacent signs, and add a constant to the entire parent row if needed to make it positive. Magnitudes at this step depend only on the absolute values of the current row's coefficients. The extra overall coefficient sign does not change any absolute comparison test.

Define S_t=Σ_(a∈M_t) 2^(number of nonzero entries of a−1). This is a bound on coefficient stencils up to overall sign; it is exact for the final sign-unrestricted version of the stencil. The two endpoint signs of a literal cell can constrain the final lift, so only the upper bound is used below. The magnitude counts at depths 0 through 7 are 1,1,2,4,26,164,2839,72558. Direct inductive expansion gives |M_t|≤2^(t(t−1)/2) and S_t≤2^(t(t+1)/2), with endpoints nonzero throughout.

On a tape of H gaps, let B(H,D)=Σ_(0≤t≤min(D,H−1)) (H−t) S_t. Each placed cell stencil has at most S_t coefficient words up to sign. Therefore all sign-test and accidental comparison forms involving up to four placed cells are contained in a list of at most Σ_(j=1)^4 (2 B(H,D))^j words, before removing zeros and duplicate words. This includes a distance test and sums/differences of distance forms. Passing from gaps to prime coordinates is a fixed adjacent difference of coefficient vectors and does not increase the count. For the anchoring method in the coarse-mesh note, one may instead forget distances between active labels. Before merging sites there are at most four intervals, each with at most D+2 prime labels. Recording their starting positions in a compressed run and the stencil of each interval gives the H-independent bound Σ_(j=1)^4 [8(D+2)Σ_(t=0)^D S_t]^j: each of at most four prime-label intervals occupies consecutive positions in their compressed union. This list is an upper bound, so even inconsistent overlapping sign choices do not threaten it.

The new distinction is between the finite coefficient alphabet and the analytical cost of a tuple of growing dimension. Bounding the former doesn't control the latter, and a typical-start statement doesn't certify the wall at prime 2.

Replay for the magnitude count:
```js
let A=new Set(["1"]);
for(let depth=1;depth<=7;depth++){
  const B=new Set();
  for(const w of A){
    const a=w.split(",").map(Number);
    let sets=[[a[0]]];
    for(let i=1;i<a.length;i++){
      const lo=Math.abs(a[i]-a[i-1]), hi=a[i]+a[i-1];
      sets=sets.flatMap(v=>lo===hi?[[...v,lo]]:[[...v,lo],[...v,hi]]);
    }
    for(const v of sets)B.add([...v,a.at(-1)].join(","));
  }
  A=B;
  console.log(depth,A.size);
}
```
