# Two odd channels can force unequal charging

The [isolated-channel law](https://github.com/eliottcassidy2000/math/commit/e31453e66f4fabf5a92abceda5cfb7955829d761) confines genuine uneven splits to the quartic case for *isolated* complete channels. In the [overlap model](https://github.com/eliottcassidy2000/math/commit/0bcdbd6aa2253b18f4d628c03b38608647ab3634), two odd primes already suffice. The following three-site family gives the exact cutoff and the full log-log exponent.

Let p<q be odd primes and r=pq. Give two sites the retained remainder menu {1} and the third the menu {p,q}. In logs of base-prime mass, each of the two sites can buy both channels for unit price w=r+1. At the third site the separate p and q prices are U=r+q and V=r+p: remainder q pays the p test, remainder p pays the q test. Put
```
A=log F_p(X)/(p−1),  B=log F_q(X)/(q−1),
F_d(X)=log X/(log log X)^(2d−1).
```
Ignore constant errors first. For large X, A>B>0. Symmetrize in the first two sites: their common mass t must be at least A/2, and at the exceptional site the least masses in the p and q channels are (A−t)_+ and (B−t)_+. Thus the exact cost is the minimum of
```
2wt+U(A−t)_++V(B−t)_+,    t≥A/2.
```
The slope up to B is 2w−U−V=2−p−q<0. The slope between B and A is 2w−U=r+2−q>0. Therefore t=max(A/2,B), and the third site *never* has to pay into the q channel, even though that channel is allowed there. The common sites are forced strictly above half of the stronger p quota exactly when q<2p−1 for large X. In the equality case B<A/2 because F_q<F_p. The first such pair is (p,q)=(5,7).

The resulting bounded-discard product bound is
```
if q<2p−1:  ∏ A_i ≫ F_p^(U/(p−1)) F_q^((2w−U)/(q−1)),
if q≥2p−1:  ∏ A_i ≫ F_p^((2w+U)/(2(p−1))).
```
These are sharp for the pair-constraint LP. As a certificate for the first line, give the two p-edges to the third site mass U/2 each in the normalized inequalities, and the corresponding q-edges mass (2w−U)/2 each. Loads at common sites are w, the special p-load is U, and the special q-load is 2w−U≤V. For the second line use the same p-edges and put weight w−U/2 on the p-edge joining the two common sites. These dual certificates absorb the O(1) losses in the original inequalities; as usual a coefficient beyond a sufficiently large fixed polylog box supplies the bound automatically. For the original setup and discard assumption see the [residue-resolved pair inequality](https://github.com/eliottcassidy2000/math/commit/142915adc449df653d48ea8bb8745eb52c6fe1ae). The degree r test is redundant by the minimal-degree inequality.

At r=35, t=B≈(log log X)/6 rather than (log log X)/8. The exact leading exponent is 31/2 and the denominator exponent is 235/2:
```
∏ A_i ≫ F_5^(21/2) F_7^5 = (log X)^(31/2)/(log log X)^(235/2).
```
Measuring t in units of log log X, the explicit leading optimum is (1/6,1/6) on the two mixed sites and (1/12,0) on the exceptional site's two channels. Constraining the common sites to the baseline 1/8 instead costs 191/12, strictly greater than 31/2. This comparison concerns costs within a fixed arithmetic support stratum; no dense family of actual starts in it is asserted.

## Sharpness range in this family

With m≥2 identical common sites and one exceptional site the objective is mwt+U(A−t)_++V(B−t)_+, by the same averaging. For m≥3, mw−U−V≥r+3−p−q>0. Consequently the over-half phenomenon in this canonical family requires exactly two common sites. It is an effect of charges shared between degrees, rather than of a quartic exceptional local discriminant weight.
