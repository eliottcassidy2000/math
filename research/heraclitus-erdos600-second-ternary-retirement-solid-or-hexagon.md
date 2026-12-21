# The second ternary retirement layer is a solid or a hexagon

Continue the [first retirement scale](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/heraclitus-erdos600-ternary-product-minimum-retirement.md) and [Shannon's exact lex rebate](https://github.com/eliottcassidy2000/math/blob/7273505cb4246624f4792ef5f5cf0c2087639d4c/research/shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md). In the ternary Hamming host, a legal retirement R meets each coordinate line in 0, 2, or 3 sites. This ensures every surviving edge has its original triangle before cloning. The gain below is for this finite sparse host, not unrestricted Erdős #600.

**The next size above 2^d is k=3·2^(d−1).** At this size, up to coordinate and symbol relabeling, for d≥2 there are exactly two types:
1. A solid [3]×[2]^(d−1).
2. A hollow six-cycle C₆×[2]^(d−2), where C₆ is the off-diagonal cells of a 3×3 array, in Hamming adjacency.

For d≥6, the exact best net edge gain at this second size, after restoring the original order by cloning k survivors once, is
```
(d+1)k/2 + Σ_(0≤i<k) s₃(i),
```
attained only with the solid retirement type. The hollow type's own exact optimum is dk/2 + Σ_(0≤i<k) s₃(i).

## Classification

In any coordinate direction a nonempty retirement has at least two nonempty slices (one would create a singleton line). Each nonempty slice is itself legal. Induction proves the 2^d minimum; equality forces exactly two slices and these slices are identical, hence a binary Cartesian box. More generally if every coordinate uses only two values the entire nonempty retirement fills this binary box: every occupied site must admit its other value in each coordinate.

A larger retirement therefore has some coordinate with all three slices present, each of size at least 2^(d−1). At the next candidate size, every slice is a minimal binary box. Denote them A,B,C, each of size h=2^(d−1). There is no point belonging to exactly one slice. If two are equal, the third is contained in and hence equal to those, giving the solid case. Otherwise two distinct boxes overlap in at most h/2, and A=(A∩B)∪(A∩C). Both intersections must have size exactly h/2 and be disjoint. By symmetry this holds for all three pairs. An overlap of h/2 forces the corresponding boxes to differ in exactly one coordinate. Three distinct tuples of coordinate supports at pairwise Hamming distance one can vary in only one common coordinate, with all three two-symbol subsets appearing there. This is precisely the hollow case. The two types are legal, so the size is attained. In labeled coordinates their counts are d·3^(d−1) and 6·binom(d,2)·3^(d−2).

## Edge accounting and a sharper lex guard

If C is the clone set of k survivors, the net edge gain is e(R)+e(C)−e(C,R). This follows from the two appearances of 2dk (the ambient degree sums on R and C), which cancel. One cloned vertex adds one copy of each incident edge; an internal edge with both endpoints cloned adds one further edge. Every surviving three-site line remains a full tripartite graph of fibers of size one or two, so the repair is legal. The exact old induced edge counts are e(R)=(d+1)k/2 for the solid and dk/2 for the hollow. The [lex edge-isoperimetric input in Shannon's proof](https://github.com/eliottcassidy2000/math/blob/7273505cb4246624f4792ef5f5cf0c2087639d4c/research/shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md) bounds e(C) by the ternary digit sum.

To attain equality, put the binary-support coordinates first in the lex order and prioritize each coordinate's excluded symbol. Use the first k lex words in this ordering. Any word with excluded symbols in at least two binary-support coordinates has neither a retired vertex nor a retired neighbor. For the solid the first word with at most one excluded symbol has zero-based lex index 3+3²+⋯+3^(d−2)=(3^(d−1)−3)/2: keep just the most significant binary coordinate at its excluded symbol, place all other binary coordinates at their first ordinary symbol, and minimize the final unrestricted digit. For the hollow, put the two C₆ coordinates last, giving the same expression starting at 3², namely (3^(d−1)−9)/2. Both indices are at least k for d=6, and remain so by induction since raising d multiplies the leading term by 3 while k only doubles. Thus the lex optimum has e(C,R)=0 in both cases. As a side effect the same sharper priority order verifies Shannon's first-layer optimum already for d=5: when all coordinates are binary-support, the first unsafe index is (3^(d−1)−1)/2, which is 40>32 there.

Small checks enumerate all 3×3 legal masks and all triples of legal slices for d=3.
```js
const z=[];
for(let m=0;m<512;m++){
 let valid=true;for(let i=0;i<3;i++)for(let d=0;d<2;d++){
  let n=0;for(let j=0;j<3;j++)n+=m>>>(d?3*i+j:3*j+i)&1;
  if(n===1)valid=false;
 }if(valid)z.push(m);
}
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t};
const kept2=z.filter(m=>pop(m)===6).length;
let kept3=0;for(const a of z)for(const b of z)for(const c of z)if(pop(a)+pop(b)+pop(c)===12&&((a|b|c)&~((a&b)|(a&c)|(b&c)))===0)kept3++;
if(kept2!==12||kept3!==81)throw Error([kept2,kept3]);
console.log(kept2,kept3);
```
