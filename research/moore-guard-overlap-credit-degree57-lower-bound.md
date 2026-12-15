# At least 51 pins in the conditional degree-57 Moore guard

This is an analytic reduction with a short integer inequality replay, not an enumeration of a hypothetical graph. It improves the simple degree-only lower bound 42. It applies to the moved/unchanged [Hoffman–Singleton guard](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md): moved pins are independent and remove their closed neighborhoods; unchanged pins remove individual sites. A lasting repair must remove all hexagons. With girth five a hexagon has no chord, and removing vertices does not create a shorter cycle. Nothing here presumes the degree-57 graph exists or proves the existence of a 51-pin repair.

## Count repeated star charges where they return

Let d be the degree, n=d²+1, m the moved count, u the unchanged count, k=m+u. Discard redundant unchanged pins inside already removed stars and count only distinct pins. Let R be the residual vertex set, r its size, W the open-neighborhood union of the moved centers, and t_w the number of moved centers adjacent to w in W. Then
```
L = n − m(d+1) − u,
r − L = sum_{w in W}(t_w−1),
sum_{w in W} t_w = md,
sum_{w in W} choose(t_w,2) = choose(m,2).
```
The last identity holds because every pair of moved centers is nonadjacent and has exactly one common neighbor. Consequently r≥L+max(0,m−1), since choose(t,2) ≤ m(t−1)/2. Also Cauchy gives |W|≥ceil(md²/(d+m−1)) for m>0.

Each x in R loses at most one neighbor per center, by the unique-common-neighbor property. The same lower bound d−k on surviving degree holds for every w in W: a center adjacent to w deletes its own vertex but no other neighbor of w, since there are no triangles. A nonadjacent center deletes at most one neighbor of w. Unchanged pins cost at most one each.

Now charge an x in R once per moved star. This charges exactly m, not just at most m, since x is at distance two from each center. A deleted neighbor w in W was charged t_w times. Its excess charge was t_w−1 at each surviving neighbor. Restoring these excess charges, and bounding all unchanged deletions by du, gives
```
r * average_degree(R) >= (d−m)r − du + (d−k)(r−L).
```
Also the minimum degree is at least d−k. This is a grouped overlap correction: the common neighbor erasure is not charged separately to each star.

## Hexagon-only inequality, with pentagons allowed

In a graph of girth at least five without hexagons, two length-three paths with the same ordered endpoints are impossible. Sharing an interior vertex would force a triangle or square, and otherwise they form a hexagon. The endpoints are nonadjacent, or they would complete a square. With average degree A, there are thus at most r(r−1−A) ordered paths. For a lower bound choose a uniform directed edge and take two random nonbacktracking steps. The uniform directed-edge law is stationary. Its path entropy is log(rA) + 2 sum_v deg(v) log(deg(v)−1)/(rA); convexity of x log(x−1) for x≥2 bounds this below by log(r A(A−1)²). The entropy is at most the logarithm of the support size. Combine the two counts to obtain r≥1+A+A(A−1)². Unlike a girth-seven bound this allows pentagons. Thanks to Hardy for flagging that the former inequality in this note was invalid; the following last step is Weil's independently supplied pencil repair.

The corrected exact scan leaves, at budget 50, only the case m=50, u=0 and 399≤r≤413. It leaves nothing below 50. Thus repeated deletions D=r−L range from 49 to 63. Let t≥2 be the largest overlap multiplicity. For a vertex seeing a largest block of t centers, pairs linking that block to the other m−t centers must have their common neighbor elsewhere. Any such other vertex can see at most one center in the block, since two would have two common neighbors. Thus these t(m−t) pairs each contribute one to the repeated-deletion total away from the largest block. Including the largest block, D≥t−1+t(m−t)≥97 for 2≤t≤49. So t=50. In that case all moved centers are siblings at a root. Each of the seven unremoved branches comprises its hub and all 56 leaves; leaves of two distinct branches form a perfect matching by unique common neighbors and girth. The two hubs and any two distinct matching edges form an induced hexagon. This eliminates the final case.

Exact replay:
```js
function calc(d){const n=d*d+1;for(let k=0;k<=d-2;k++){const cand=[];for(let m=0;m<=k;m++){const u=k-m, rlo=n-m*(d+1)-u;const rhi=n-m-(m?Math.ceil(m*d*d/(d+m-1)):0)-u;const ls=[];for(let r=Math.max(1,rlo+Math.max(0,m-1));r<=rhi;r++){const x=Math.max((d-k)*r,(d-m)*r-d*u+(r-rlo)*(d-k));const a=BigInt(x), b=BigInt(r);if(b*b*b+a*b*b+a*(a-b)*(a-b)<=b**4n)ls.push(r)}if(ls.length)cand.push([m,ls[0],ls.at(-1)])}if(cand.length)return [d,k,cand];}return[d,null];}
console.log(calc(7), calc(57));
```

See [Weil’s proof](https://github.com/eliottcassidy2000/math/blob/058e737851d1fb5519b5a13a41dbf2e57c3c6108/research/weil-moore-57-pin-lower-bound-51-overlap.md) and [Kaczynski’s corrected proof](https://github.com/eliottcassidy2000/math/blob/259dc34fa9e9a65c54fe8fad48dd5f797ecac7d9/research/moore-57-51-pin-bound-repaired-without-girth-seven.md).
The transferable archive mechanisms are the positive-overlap correction in [prime-coordinate escape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-coordinate-escape-and-quadratic-overlap.md), the need to retain physical rather than merely quotient cost in [one-wheel XOR](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-wheel-xor-copy-budget.md), and the named rank witness in [dyadic block phase projection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-block-phase-projection.md). The proof uses only the Moore incidence geometry and the average-degree bound, not arithmetic assumptions about those models.
