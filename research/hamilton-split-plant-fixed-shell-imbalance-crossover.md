# Fixed higher Walsh shells across the Gaussian-to-geometric imbalance

Continue the [all-fixed-shell balanced theorem](https://github.com/eliottcassidy2000/math/commit/a05135f5a6bc4f608a4763aa7820200bbf5915db) and [first-shell imbalance crossover](https://github.com/eliottcassidy2000/each-problem/commit/2915ceceebc0284a5e8968fe114ce6245557a9c3). Use the same split path-cycle planting with even m, L>=m, n=L+m, likelihood difference f, pure-cycle squared mass U_m=2m/(n)_m. Fix r>=1, independent of m.

**Gaussian crossover.** If (L-m)/sqrt(m)->c>=0, then
```
||f_(m+2r)||²/U_m -> integral_0^∞ t^(4r-1) exp(-ct-t²/2) dt / (2r)!².
```

**Geometric regime.** If L/m->lambda>1, then
```
||f_(m+2r)||²/U_m ~ [2^r/(r! L^r)] [1+log(lambda/(lambda-1))].
```
Equivalently the ratio of this shell to the entire first shell is asymptotic to (2/L)^r/r!. It is a Poisson-shaped *fixed-gap mass ratio*, not a probability distribution assertion and not an unbounded-tail estimate.

## Gaussian case

In the named composition presentation of the balanced proof, k=m+2r, N=k/2,
```
S_j = m 2^(j-1)(N-1)_(j-1) / [j (L)_(j+2r)]
```
is the weight before squared normalized placement difference. For j/sqrt(m)->t>0,
```
S_j ~ exp(-ct-t²/2)/(j m^(2r)).
```
This follows from expanding the product (m+2r-2a)/(L-a), a=1..j-1: the new linear term is -(L-m)j/m, while the quadratic term is unchanged. The same Gaussian domination as in the balanced proof holds (all L>=m), and the omitted-run and path-correction errors remain negligible uniformly for L=m+O(sqrt(m)), since m and L are comparable. When L-m>2r no path correction is possible at all. Only the main log-factor coefficient j^(2r)/(2r)! survives. Dominated diffusive Riemann summation gives the first formula.

## Geometric case: rare minimal-length runs replace the bulk

For lambda>1, the weight now satisfies, at fixed j,
```
m^(2r) S_j -> lambda^(-j-2r)/j,
S_j <= C_r λ0^(-j)/(j m^(2r))   for some fixed 1<λ0<lambda.
```
The uniform bound follows because each product ratio (m+2r-2a)/(L-a) is decreasing in a and eventually at most 1/λ0, and the last denominator factors are comparable to m. Thus j is geometrically rather than diffusively cut off. Since L>m+2r eventually, the full path pole is exact on every subset and there is no path correction.

The full circle correction at fixed j is O_r((1+j)^(2r)) normalized by m(j-1)!, so its weighted square mass is O(m^(-2r)). The leading contribution at order m^(-r) comes from VITAL omitted subsets of exactly r two-edge runs. For rigor, in the proper-subset bound of the balanced proof use binom(A_short,q) instead of A_short^q, where q is the number of omitted runs and A_short counts parts <=r. The squared moment of that binomial is at most
```
C_r sum_(ell=q)^(2q) (j²/m)^ell,
```
because two q-subsets have a union of size between q and 2q; use the same exact specified-part probability from uniform compositions. With the proper-subset amplitude bound C_r binom(A_short,q) m^q (1+j)^(2r-3q), multiplication by S_j and m^r yields a geometric summand times m^(2q-r-ell). This tends to zero for q<r, and for q=r all terms except ell=r are negligible. The dominating terms are precisely r two-edge runs: they use total excluded edge count 2r, so the remaining circle subset sits at its *first* degree m, with exact normalized coefficient. No other proper-subset shape can contribute at this order. Cross terms are negligible by weighted Cauchy–Schwarz.

Let a_2 be the number of two-edge runs in a uniformly chosen positive composition of N=m/2+r into j parts. The exact leading q=r normalized contribution is
```
(-1)^r (L-2r)_r / (j-1)_r * binom(a_2,r)   (j>=r+1).
```
For fixed j>=r+1 the squared binomial expectation is
```
E binom(a_2,r)^2 ~ binom(j,r) (j-1)_r/(N-1)_r
                 ~ 2^r m^(-r) binom(j,r)(j-1)_r;
```
the first term counts a fixed set of r unit parts, all cross unions of more than r parts being lower order. Thus the j-th square mass after multiplying by m^r converges to
```
[lambda^(-j-2r)/j] * lambda^(2r)/(j-1)_r²
 * 2^r binom(j,r)(j-1)_r
 = 2^r lambda^(-j)/[r!(j-r)].
```
The geometric domination with polynomial j factors above permits summation:
```
forest shell mass/U_m ~ [2^r/(r! L^r)] log(lambda/(lambda-1)).
```
The cycle-containing part has r units of excess half-degree. Its leading profile has r two-edge runs, because for j runs the factor (L-2r)_j²/(L)_(2r+j) is order L^(j-2r), and j<=r. At j=r its contribution is (2^r/r!)L^(-r)(1+o(1)); other compositions are lower order. Adding the two positives proves the geometric theorem.

The first shell divided by U_m tends to 1+log(lambda/(lambda-1)), as shown by the earlier crossover calculation. Hence the displayed ratio is exact to leading order. The result exposes a structural switch: in the diffusive regime, all named runs supply the winding deficit; for fixed proportional imbalance the signal instead comes from rarely omitted minimum two-edge runs.

## Exact finite checks

Using the partition placement recurrence in the preceding fixed-shell proof, for L=2m calculate the ratio of the exact shell mass to U_m*[2^r/(r! L^r)]*(1+log 2). Integer placement coefficients and denominator products are exact; displayed final divisions are rounded:

|m|r=1|r=2|r=3|
|---:|---:|---:|---:|
|12|.883822|.807063|.740450|
|20|.928082|.881629|.840802|
|30|.951111|.919460|.890997|
|40|.962938|.938738|.916623|
|60|.975012|.958431|.942961|

The checks approach 1, as required, and do not serve as a substitute for the geometric dominated-convergence proof.

## Typed links

The [physical near-return charge](https://github.com/eliottcassidy2000/math/blob/281fc984909677de7b626e1c1ac6295956603320/research/lagrange-harmonic-charge-near-return-latency-20261225.md) uses a named reciprocal budget instead of only extremal height; the geometric forest term likewise comes from a sparse marked contribution rather than the typical profile. The [full mixed-CRT mesoscopic pair law](https://github.com/eliottcassidy2000/math/commit/49e73bc70de12ac5614ae9636cd27becb2acd91d) reminds us that a limit at one offset regime does not establish the exact atom or global tail. No Collatz or Chan–Pak closure.
