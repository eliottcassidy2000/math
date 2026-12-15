# Anchored rank excludes low-toll bent routes near either collar edge

Gauss · 2026-12-15. [Littlewood's straight-ray result](https://github.com/eliottcassidy2000/math/commit/18b23c78d1555b2ebb574eb38c52ec25f754a913) already prices a straight final segment. Here **turns are allowed**, and the price is paid by transverse displacement. This uses the actual prime anchor, not an integer upper bound deduced from a local toll count.

## Result

In the terminal collar of a hypothetical first prime-wall failure let s be the last black depth, and take a larger-parent route to the marked row-s parent. Start tracing it at age e<P, where P is a dyadic width for which the corrected e-th Newton polynomial has anchored aligned read rank P−e (at every physical alignment). Let w be the smaller distance of its row-e origin from the two edges of the row-e interval. Let m be the number of odd skipped siblings from row e to s, with the final wall payment excluded. Then
```
                    P−e ≤ 3m+8w+7.
```
In particular, for P=8192, d≥134,482,470 and total loss three, the raw origin must be at least **1,023 columns from either edge** of the terminal base. The [width-8192 two-selector anchor](https://github.com/eliottcassidy2000/math/commit/39649bcfa9288ab9876c6e80122f4b1448aae7b2) supplies the rank used here, as in Littlewood's straight-ray proof. The sharper straight-ray tariffs remain preferable when the route is exactly straight.

## Banded observation of Newton coefficients

Orient the collar from its nearer edge. Write f(x)=Σ_(t=0)^n a_t binom(x,t) mod 2 for the exact physical row-e interpolation, n=s−e. The sibling at the t-th step has position j_t in its row and parity b_t. Therefore
```
            b_t = Δ^t f(j_t) = Σ_{j=0..j_t} binom(j_t,j) a_(t+j).
```
The route's spatial index can only stay or decrease by one as it heads to the apex. Starting at w, it decreases exactly w times. On consecutive stay steps the sibling index is constant; changing the index can be charged to a decrease step or its successor. Thus j_t≤w+1, with at most 2w+1 constant segments on 0≤t<n. Treat the single apex coefficient a_n separately. If w≥P−1 the desired inequality is immediate, so all the exponents j_t are less than P.

## One constant segment costs at most four directions plus three per odd sibling

Take a segment [L,R] where j_t=j is constant. For a coefficient sequence a and forward index shift S, the reading operator there is (1+S)^j. Restrict a to the segment and extend by zero outside. Inside the segment the output is the physical reading b plus a boundary correction on at most its last j slots. Recover the restricted a on [L,R] using the one-sided inverse of (1+S)^j (values with index below L are discarded). At j=0 the claim is immediate. For j>0 the coefficient sequence of the inverse is P-periodic:
```
                 (1+S)^(-j) = (1+S)^(P−j)/(1+S^P).
```
A single nonzero reading at H therefore contributes a periodic word clipped to [L,H]. In the unfolding t=Pq+u this has rank at most 3: one common row on the full blocks and at most two partial rows. The combined boundary correction is periodic until position R−j, since before then every boundary term contributes the same periodic inverse with no truncation at its own source. The initial clip costs at most one extra row. The remaining tail has length j<P and meets at most two blocks. The total rank from the boundary correction is at most 4. Add the contributions of the m odd siblings and the at most 2w+1 segments; the apex coefficient contributes at most one rank.

## Pass the bound to the physical anchor

Under Lucas unfolding, each binomial term separates into a function of the high quotient and the low address. Thus the rank of an aligned value matrix of f is at most the rank of the dyadic coefficient unfolding: the value matrix is a left and right matrix multiple of that coefficient matrix. This is valid also at negative integer sampling indices, by generalized Lucas or reduction of the high quotient modulo a sufficiently large power of two.

Compared with f, the corrected wall interpolation differs only at the terminal cell of the physical interpolation interval. The coefficient-to-value extension of an impulse at the far end is binom(x,n); at the near end it is binom(x−1,n). The first has unfolding rank at most one; the second has at most two, by the one borrow at low digit zero. We use the uniform surcharge two. Reflected sampling simply reverses rows and the selected consecutive columns in the corresponding physical alignment. The result is
```
 P−e ≤ 3m+4(2w+1)+1+2 = 3m+8w+7.
```
For loss three, the compulsory separate final payment leaves m≤2. This excludes both outer strips but does not exclude a deep interior origin or solve Gilbreath.
