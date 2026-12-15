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

## Final numerical implication

Without hexagons, R has girth at least seven. The [irregular Moore bound of Alon–Hoory–Linial](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf#page=1) gives r≥1+A+A(A−1)+A(A−1)² for average degree A≥2. This expression is increasing for A≥2. Use the larger of the two degree bounds above and check the finite integer ranges. At d=57 there is no compatible r for k≤50. The first compatible budget is 51: the inequality screen admits m=50,u=1 (r from 398 through 1666) and m=51,u=0 (342 through 1650); these are not constructions. At d=7 the same arithmetic leaves only m=k=5, r=14 at the five-pin budget, consistent with the stronger finite six-pin result.

Exact replay:
```js
function calc(d){const n=d*d+1;for(let k=0;k<=d-2;k++){const cand=[];for(let m=0;m<=k;m++){const u=k-m, rlo=n-m*(d+1)-u;const rhi=n-m-(m?Math.ceil(m*d*d/(d+m-1)):0)-u;const ls=[];for(let r=Math.max(1,rlo+Math.max(0,m-1));r<=rhi;r++){const x=Math.max((d-k)*r,(d-m)*r-d*u+(r-rlo)*(d-k));const a=BigInt(x), b=BigInt(r);if(b*b*b+a*b*b+a*(a-b)*b+a*(a-b)*(a-b)<=b**4n)ls.push(r)}if(ls.length)cand.push([m,ls[0],ls.at(-1)])}if(cand.length)return [d,k,cand];}return[d,null];}
console.log(calc(7), calc(57));
```

The transferable archive mechanisms are the positive-overlap correction in [prime-coordinate escape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-coordinate-escape-and-quadratic-overlap.md), the need to retain physical rather than merely quotient cost in [one-wheel XOR](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-wheel-xor-copy-budget.md), and the named rank witness in [dyadic block phase projection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-block-phase-projection.md). The proof uses only the Moore incidence geometry and the average-degree bound, not arithmetic assumptions about those models.
