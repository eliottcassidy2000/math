# All odd coprime quadruples: additive Helly law via a component ledger (pass 126)

Directory 000065: operational technology excluded. Independent completion of [four-axis order-three result](https://github.com/eliottcassidy2000/math/commit/c7bbca15d5e48a0dbf6946c80d030959cb518775). For four pairwise coprime odd orders 3<=p<q<r<s, every tape length divisible by pqrs has exact first radius T=(p+q+r+s−4)/2 of a simultaneous near-period word outside the common-period T-ball.

The star upper bound stands. For t<T, choose an s-periodic B within t of W. Its quotient lies within floor(2t/s)<=3 of each of the other three codes, since 2t<=p+q+r+s−6<4s. The [triple theorem](https://github.com/eliottcassidy2000/math/commit/0dc3d082ecc6f1b6e6d8c39a5457dd8be5cd3b84) places B within three quotient changes of their common code. Complement the common baseline. B has b=1,2,3 black s-lines, else W is already within t of the common code.

Let A,D be additions/deletions; A+D<=t; delta=wt(W)−t>0. Then delta>=bs+2A−2t. For an axis r let u>=1 be its count of positive majority lines, h the number of surviving B-points on those lines, A_r added points on them. Each meets at most b original s-lines, hence h<=bu. The total saving from majority rounding must be at least delta, giving the key ledger:

    2(A−A_r) <= 2t−bs+2h−ru.

A component of a union of lines in already-used directions is contained in a fixed coordinate of every unused direction. Any new-direction line intersects a given component in at most one point. We count components, rather than pairwise crossings.

**b=3 impossible.** Since r>=7, r−6>0, use h<=3u, u>=1. RHS<=p+q+r−2s−6−(r−6)=p+q−2s<0.

**b=2 impossible.** For u>=2 the RHS<=p+q+r−s−6−2(r−4)=p+q−r−s+2<0. Thus just one r-majority line. It connects h original s-lines (h=0,1,2); the union has at most 3−h components. A positive q-line requires >=(q+1)/2−(3−h)=(q−5+2h)/2 additions outside the union. The ledger gives only <=(p+q−s−6+2h)/2, one or more fewer since p<s.

**b=1.** If u>=3 the RHS<=p+q+r−6−3(r−2)=p+q−2r<0. If u=2 the union of the s-line and the two r-lines has at most 3−h components. A q-majority needs >=(q−5+2h)/2 off-union additions, but ledger gives <=(p+q−r−6+2h)/2, impossible. Thus u=1; available additions outside the union <=(p+q−6+2h)/2, and its component count <=2−h. Two positive q-lines would require at least q−3+2h off-union points (they are disjoint), exceeding the budget since p<q. There is precisely one q-majority line. Let k be its black intersection count with the prior union, at most 2−h. It consumes >=(q+1)/2−k of the off-union additions, leaving <=(p−7+2h+2k)/2. It joins at least k old components because each has fixed q-coordinate. The new union has at most 3−h−k components. A p-majority line can take at most that many points from the union, and requires >=(p−5+2h+2k)/2 outside. Exactly one edit is missing. Contradiction.

This is all-order in the individual coprime moduli and length; the argument does not assume primes or dominant sizes. Examples with smallest order >3: 5,7,11,13 ->16; 7,11,13,17 ->22; 9,25,49,121 ->100. The component ledger is a combinatorial substitute for tracking pairwise debts. It explains why a new axis costs an additive price.

## Atlas roots
- [Compulsory stars and intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/compulsory-star-intersection-two-batch-tree-search.md): shared bridge cannot pay independent mandatory branches.
- [Affine syndromes with interval clauses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndromes-and-must-hit-intervals.md): project while retaining the constraint for the next layer.
- [Crossing interval parity / dual budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-interval-parity-planar-dual-budget.md): contract connected components before assigning charge.

Shannon's finite left/right gluing keeps one shared digit even when product overlap vanishes. Similarly our component count is the shared physical overlap that remains after two axis margins close. This is a finite exact discrete theorem, not a proof of an arithmetic shtuka.
