# Five primitive phase moduli can have arbitrarily large positivity penalties

The [five-modulus 64 versus 65 example](https://github.com/eliottcassidy2000/math/blob/3da4665ae0027e0e75fef511534f48fa68885429/research/weil-marked-tower-multiple-residue-reset-positive-window.md) is the first member of an explicit family. Take four pairwise coprime integers (p,q,r,s>1), with (p\) the smallest. Ask to reset the **separate** arity marginals at

    pq, pr, qr, qs, rs.
Their common gcd is one. The root-count lower bound is (deg Q+1), with

    Q=[pq][pr][qr][qs][rs] / ([p][q]^2[r]^2[s]),    [d]=(1−z^d)/(1−z).
The minimum nonnegative span is **(deg Q+p)**, so the positivity penalty is exactly **(p-1)** and is unbounded even with overall gcd one. At the minimum the optimal profile is unique up to translation; its unit-bin weights are proportional to the coefficients of (Q[p]).

## Low-order blockade

Pairwise coprimality shows that the only repeated nontrivial roots are those of the single factors (p,q,r,s), with the multiplicities displayed. Extracting the factors (1-z) from the quotient gives

    Q(z)=1−z+O(z^p).
Let (QH) be any nonzero polynomial with nonnegative coefficients. Remove any leading factor (z^k) from (H), so (h_0>0) because the constant of (Q) is one. If (\deg H=d<p-1), the first (d+1) coefficients of (QH) force (h_0\le h_1\le\cdots\le h_d), as each is the difference of neighboring (h)'s. But coefficient (d+1<p) then equals (-h_d<0), impossible. Therefore any nonnegative multiple costs at least (p-1) extra degrees.

## Attainment and uniqueness

The explicit degree-((\deg Q+p-1)) multiple

    Q[p] = ([pq]/[q])([pr]/[r])([qr]/[q])([qs]/[s])([rs]/[r])
is a product of nonnegative geometric sums. If equality in degree holds, the first (p) coefficients of (QH) force (h_0\le\cdots\le h_{p-1}). The polynomial (Q) is palindromic, being a quotient of products of palindromic factors with degree subtraction and constant coefficient one. The same comparison on the reversed polynomial forces the opposite inequalities. Thus (H) is a positive scalar multiple of ([p]), proving uniqueness on every fractional fiber. The uniform fractional phase forces the proportionality to be the same on almost all fibers, which gives the unique optimum under translation. The span is one more than the minimum degree by the fractional-fiber criterion.

With ((p,q,r,s)=(2,3,5,7)) the family recovers 64 versus 65. With four large distinct primes the gap can be as large as desired. This grows the obstruction without the tautological dilation that would come from a common gcd.
