# A fixed-exterior Moore-57 trade must replace at least 197 pairs

**Conditional theorem.** Any two distinct saturated completions of the same labeled 2,800-vertex exterior of a degree-57 Moore graph replace at least **197 of the 225 pairs**. At most 28 pairs can be shared. This concerns two completions of one exterior, not the separate problem of two matchings in a single completed graph. Neither existence nor attainability at 197 follows.

The previous [175-pair proof](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e) uses row moments. This proof starts from the [seven-contact overlap grid](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3). Its decisive extra restriction is that each size-eight grid intersection sends its six-point mate intersection entirely to **nine-contact** vertices, which cannot serve two such mates in a fixed endpoint support. The same signed identity forces a second cost in the remaining blocks.

## 1. The boundary identities in a single endpoint support

Let r be the number of replaced pairs and t(v) the number of changed contacts at v. As in the 175-pair proof, remove all common pairs. The old and new signed matrices have the same row Gram, so both row weights equal t(v), which belongs to {0,7,8,9}. The columns of either frame are orthogonal of squared norm 112. The total and second factorial incidence moments give r>=169 for a nontrivial trade.

Fix an old changed endpoint support P, with uniquely determined mate P'. Each support has 56 vertices. Intersections P∩Q with the new changed endpoint supports Q form labeled blocks on P. Every unordered pair of P lies in exactly one such block: in the new graph its unique common neighbor must be an endpoint, because the two sites are distance at least three in the exterior. A shared endpoint meets P in exactly one vertex and so cannot cover that pair. Thus the blocks have exactly 1540 unordered pairs in total. Write q for the size of a block. All q are at most nine because the supports are distinct.

At v∈P, orient each of the t=t(v) new signed columns toward the endpoint Q_i it contacts, and set
```
q_i=|P∩Q_i|,  s_i=|P∩Q_i'|.
sum_i(q_i−1)=55,        sum_i(q_i−s_i)=56,
hence sum_i s_i=t−1.
```
The first identity is the block design based at v. For the second, expand the signed column of P in the new orthogonal basis and evaluate at v. Its coefficient on Q_i is (q_i−s_i)/56: the other two intersections in the signed scalar product agree in pairs, by symmetry of the closed-neighborhood operator E=I+D and E1_P=1−1_{P'}. This is an identity for each endpoint's view at each site, not just a sum over a seven-contact grid.

We also use the size-nine rule q=9 ⇒ s=0. To see it, the two 56-site packings have 47 exclusive centers on each side. The unions of their exclusive closed neighborhoods intersect in 48·47 sites: the exterior closed neighborhoods have size 49, are disjoint within each packing, and the difference of their union indicators is the negative difference of the mate indicators, of squared norm 2·47. An opposite pair of centers covers at most one shared site, or two if adjacent. Opposite adjacency is a matching. Thus equality in 48·47 ≤ 47²+47 forces every exclusive center to be adjacent to an opposite one. Every center of P is therefore covered by Q, so none belongs to Q'.

At t=7, the q_i sum to 62 and are at most nine, so there are six nines and one eight. The size-nine rule and sum_i s_i=6 say the eight has s_i=6.

## 2. Low sites and mate sites compete for the same block budget

In P let L,e,h count sites of weights 7,8,9. The other old changed pairs each contribute two contacts to P, and P itself contributes 56. Hence
```
L+e+h=56,           e+2h=2r−338.
```
Let a be the number of blocks of size eight with paired overlap six, and b the number of size-nine blocks. Each of the a distinguished eight blocks has a distinct mate block of size six. In such a mate block the opposite overlap s is 8. Since the row's entire opposite-overlap budget is t−1, each of its six sites must have t=9, and the a mate blocks are disjoint within P. Moreover, no site in these mate blocks can be in a distinguished eight block: that would charge six more to an already exhausted budget of eight. The two elementary capacity tests are therefore L<=8a and 6a<=h.

Write R=1540−43a−36b for the unordered-pair count left for all other blocks. Each weight-seven site occurs in one distinguished eight block and six size-nine blocks. Restricted to these sites, ordered pairs are not needed: their unordered pairs occur at most once. The convex integer lower bound on unordered pairs in k buckets holding m incidences is
```
F(m,k)=k binom(floor(m/k),2)+(m mod k) floor(m/k)   for k>0,
F(0,0)=0, F(m,0)=infinity for m>0.
```
Consequently F(L,a)+F(6L,b)<=binom(L,2).

There is an independent demand on R. At a site of a distinguished six block, one block contributes 5 to the sum of q_i−1, and all distinguished eight blocks are excluded there. The size-nine blocks contribute multiples of 8. The remaining blocks must therefore contribute at least 2, since 55−5=50 is 2 modulo 8. This costs 12a in the sum over sites. At a weight-eight site in none of the distinguished eight blocks, there is no distinguished six block either, and the size-nine contributions are multiples of 8. The remaining blocks must contribute at least 7 since 55≡7 mod 8. At most 8a−L weight-eight sites can use the distinguished eight blocks, as L of those incidences are already occupied. Summing all contributions from the remaining blocks gives exactly 2R, so
```
2R >= 12a + 7 max(0,e−(8a−L)).
```

## 3. Exact finite check

The following loops enumerate the necessary single-support conditions. No assumptions on independence, graph search or the distribution of intersecting blocks are used.
```js
const C=n=>n*(n-1)/2;
const F=(m,k)=>k===0 ? (m===0 ? 0 : Infinity)
  : k*C(Math.floor(m/k))+(m%k)*Math.floor(m/k);
function profiles(r) {
  const out=[];
  for(let h=0;h<=56;h++) {
    const e=2*r-338-2*h, L=56-e-h;
    if(e<0||L<0)continue;
    for(let a=0;6*a<=h;a++) {
      if(L>8*a)continue;
      for(let b=0;43*a+36*b<=1540;b++) {
        const R=1540-43*a-36*b;
        if(F(L,a)+F(6*L,b)>C(L))continue;
        if(2*R<12*a+7*Math.max(0,e-(8*a-L)))continue;
        out.push([h,e,L,a,b,R]);
      }
    }
  }
  return out;
}
for(let r=169;r<=196;r++)
  if(profiles(r).length)throw Error(r);
if(profiles(197).length!==48)throw Error("boundary check");
```
For example, before the residual demand test r=196 leaves seven profiles. Written as (h,e,L,a,b,R), they are (12,30,14,2,40,14), (18,18,20,3,38,43), (18,18,20,3,39,7), (19,16,21,3,39,7), and (h,e,L,4,38,0) for (h,e,L)=(24,6,26),(25,4,27),(26,2,28). Each fails the residual demand. At r=197 the 48 local profiles are necessary conditions only, not realizable blocks or completed graphs.

The structural takeaway is a dictionary between two matrix reads: a signed expansion limits where the mate blocks can sit, and an unsigned pair-design count measures how much space remains. Counting either bank alone misses the obstruction.
