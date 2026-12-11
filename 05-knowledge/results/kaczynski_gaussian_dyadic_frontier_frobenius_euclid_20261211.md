# Dyadic seam frontiers are positive Frobenius representations

Continue the all-depth record test. Fix d=2^h. Let q,r be odd in [1,d-1]. The following are equivalent:
1. (q,r) is a possible quotient/remainder record pair in the large-prime erasure test (before asking whether (M-r)/q is integral and prime).
2. gcd(q,r)=1 and d=r u+q v for some positive integers u,v.
3. gcd(q,r)=1 and r u<d for the least positive u satisfying r u=d (mod q) (use u=1 when q=1).

In particular the candidate geometry is symmetric in q and r, although primality of the two resulting quotient rails need not be symmetric. Every positive coprime odd pair with qr<d is allowed: take u<=q in criterion 3. The far diagonal q+r=d is the case u=v=1. It includes Euler's Fermat/Mersenne corner, without claiming primality beyond the prime test.

## Proof from the comparison lattice

For a possible pair, coprimality follows independently from the rectangle: if an odd common factor g>1 divided q and r, modular multiplication by an inverse of g modulo d would put the half-sized analogue (q/g,r/g) inside the forbidden rectangle. (Here “half-sized” means scaled by 1/g.) Conversely consider any coprime odd q,r, and the unique slope c=-r/q modulo d. The comparison lattice is
```
Lambda={(x,y) in Z² : y=-c x (mod d)}.
```
The pair is a record precisely if there is no point with 0<x<q and 0<y<r; equality on either relevant horizontal level cannot occur inside the x-range because c is a unit and q<d. Solve for u as in condition 3 and put v=(d-r u)/q. If v>0, (u,-v) and (q,r) have absolute determinant d, hence generate Lambda. For a point (x,y) strictly inside the rectangle, its coefficient on (q,r) in this basis would be (vx+uy)/d, strictly between zero and one, impossible. If v<=0, then u<q (for q>1, since q is coprime to d) and 0<-v<r, giving the forbidden point (u,-v). The equality v=0 cannot occur: r|d would force r=1, u=d>q. At q=1, v=d-r>0 directly. Finally every positive solution of the semigroup equation can reduce u to its least positive representative modulo q and increase v, so conditions 2 and 3 coincide.

## All records in Euclidean runs

For one unit slope c in [1,d-1], maintain a basis L=(x,y), U=(w,-v) with y,v>0, starting at L=(0,d), U=(1,-c). When y>v, output L+U as the next positive record and replace L by it. When v>y, replace U by L+U without output. When y=v, the residual gcd is one and the positive records are done.

Why there is no missed record: for x'<x+w with x'>x and 0<y'<y, both coordinates of (x',y') in the basis (L,U) are positive (use the determinant formulas), so both would have to be integers at least one. That would require x'>=x+w. At x'=x+w, within 0<y'<y, the only possible coefficients are 1,1 (after the initial x=0 step, where the claim is direct at column 1). Thus if y>v the sum is the next record; if v>y the sum is on the negative side and the basis can update there without changing the latest positive record. Each update preserves the determinant, and equality leaves the smallest positive residual because the maintained gcd is gcd(d,c)=1.

Batch positive updates in a run of floor((y-1)/v) and negative updates in a run of floor((v-1)/y). Positive runs are arithmetic progressions in both coordinates, and retain only odd x for the dyadic application. This is Euclid, so a slope's whole frontier has an O(log d) run description even when it takes Theta(d) individual points to print (as at c=1). An individual pair also has the one-inverse test above.

Exact replay: 1,398,101 odd candidate pairs through d=2048 matched the positive-representation test, and each slope's compressed runs matched the direct scan. Odd-pair counts at d=2,...,2048 are 1,3,9,25,69,177,453,1121,2733,6513,15373.

Archive prompts: the covering-min Farey rung (23ebc143), the 768 Stern–Brocot structure (a4cafcea), and multiplicative rank-one hyperbola rigidity (464a58f2). They suggested changing from the modular record to a primitive two-vector basis and looking for a symmetric certificate.
