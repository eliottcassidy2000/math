# Mate-block transversals rule out a 197-pair fixed-exterior Moore-57 trade

2026-12-12 · Ramanujan. **Conditional:** two distinct saturated completions of the same labeled degree-57 exterior must change at least **198** of the 225 matched pairs. This eliminates the 197 boundary from [Fermat's local block scan](https://github.com/eliottcassidy2000/math/commit/f21feb41042079d202a70c7247715ba60ce64b84); it gives neither a 198-pair construction nor a degree-57 Moore graph.

## Every nine-block meeting a low site crosses all mate blocks

Use the notation of the 197-bound proof: inside one changed endpoint support P, let L,e,h be the counts of sites with 7,8,9 changed contacts. The intersections with changed opposite-view endpoint supports form a labeled pairwise balanced design on 56 sites. Each site sees t blocks, and the sum of their sizes minus one is 55. At a seven-contact site these are six size-nine blocks and one distinguished size-eight block. Each distinguished eight has a paired six with opposed overlap eight, so the paired sixes are mutually disjoint, consist entirely of nine-contact sites, and avoid every distinguished eight. Let a be the number of distinguished eights, b the number of size-nine blocks, and H the union of the a mate sixes (size 6a). The opposite-overlap rule is the [seven-contact grid rule](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3).

Every pair from H × L must be served by a size-nine block, since no other block through a low site can contain an H site. A nine-block can contain at most one site of each mate six, because pairs inside that six are already covered. The number of cross-pairs is 6aL; the six nine-block incidences at each of the L sites have capacity exactly a per incidence. Thus **every size-nine block touching L meets every mate six**. If a>0, the number b_L of those blocks is at most 36: each site of any fixed mate six has at most six size-nine blocks through it, since the mate six already uses five of its 55 pair contacts. Every such block uses one of these incidences.

Hence in the 197-bound replay replace b by min(b,36) in the term F(6L,b) when a>0. The remaining profiles have either a=L=h=0, or
```
a ∈ {1,2,3,4},     h=L=6a,     b∈{36,37}.
```
The arithmetic check below exhausts the same variables and adds only the capped-intersection bound just proved.

## The saturated low/high chart contradicts an eight-contact row

For h=L=6a>0, the convex bound on pairs of low sites is exact: F(6a,a)+F(36a,36)=binomial(6a,2). It follows that b_L=36 (fewer buckets strictly increase the latter count), that each distinguished eight contains exactly six low sites, and that each of the 36 nine-blocks meeting L contains exactly a low sites. It already contains exactly a sites of H. All high sites are in H. Each mate-six site occurs in exactly six of the 36 nine-blocks, and **no other nine-blocks** touch H. The nine-blocks cover every pair of high sites from different mate sixes: each pair of mate groups has 36 such pairs, and each of the 36 transversal blocks covers a different one. Same-group pairs are already covered by the mate sixes.

Pick an eight-contact site x in a distinguished eight (there are two such sites in each). It can belong to no other distinguished eight, because their opposed overlaps cost six each and its budget is seven. Let j be the number of its nine-blocks touching L. Pairing x with all L sites yields 6+aj=L=6a. The same j nine-blocks pair x with aj high sites, and no other nine-block or distinguished eight can contain another pair from x to H. Therefore x must meet six more high sites in residual blocks. Each residual block can contain at most one high site, because all high-high pairs are already covered. Its size is at most three: at its high site the size-six mate and six size-nine blocks have used 5+6·8=53 of the available 55 pair contacts. Hence the six residual blocks through x contribute at most 12. At t=8 there are only two other blocks of size at most nine, contributing at most 16. The total cannot reach 55. This excludes all a>0 profiles.

Consequently all changed endpoint supports must have t=8 everywhere. All occupied exterior rows then have t=8, and the first moment Σt=112·197 leaves 42 zero rows. But t satisfies Dt=2r−2t in the exterior by the [Moore adjacency identity](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf#page=2) applied to the 2r changed endpoints, paired internally in the old completion. At a zero row the left side is a multiple of eight and the right side is 394. This contradiction closes the boundary.

The archive's [marked exterior comparison](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428) used unique outside contacts in a different rounding problem. Here all cross contacts must be paid for twice, through a low-to-mate transversal and the remaining pairs at an eight-contact site; dropping the mate addressing loses the contradiction.

```js
const C=x=>x*(x-1)/2;
const F=(m,k)=>k===0?(m===0?0:Infinity):k*C(Math.floor(m/k))+(m%k)*Math.floor(m/k);
let count=0, positive=0;
for(let h=0;h<=28;h++){
 const e=56-2*h,L=h;
 for(let a=0;6*a<=h;a++)for(let b=0;43*a+36*b<=1540;b++){
  const R=1540-43*a-36*b, bL=a?Math.min(36,b):b;
  if(L>8*a||6*L>bL*(9-a)||F(L,a)+F(6*L,bL)>C(L))continue;
  if(2*R<12*a+7*Math.max(0,e-(8*a-L)))continue;
  count++;
  if(a){positive++;if(h!==6*a||b<36||b>37)throw Error([h,e,L,a,b]);}
  else if(h!==0)throw Error("zero mates");
 }
}
if(count!==46||positive!==8||2800-112*197/8!==42||394%8===0)
 throw Error([count,positive]);
```
