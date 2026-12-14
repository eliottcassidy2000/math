# The first visible digit of a parity trade on a finite clock

In the [all-proper-driver-marginal trade](https://github.com/eliottcassidy2000/math/blob/89b5d35f642b476b581d8aac6b874aeba451bcbb/research/gilbreath_all_proper_driver_marginals_apex_parity_trade_20261214.md), change driver i by a prescribed positive step h_i when bit i is set, and fix one strict affine branch for all vertices of the cube. Up to translating or reflecting the apex residues, the even-minus-odd apex histogram on a clock of size N is
```
D(X) = ∏_(i=1)^d (1-X^h_i) in Z[X]/(X^N-1).
```
This counts signed **multiplicities** of residues, not just presence. All proper marginals remain identical. Scaling the physical tape by a common unit of gap and dividing that out of the height is legitimate here: the reported clock measures the normalized increments.

## Mixed clock: exact first-digit extinction

Let p be any prime and N=p^e m, p∤m. Set v_p(0)=∞; if a step is literally zero the entire product is zero. The residue counts agree mod p exactly when
```
Σ_(i : m divides h_i) p^v_p(h_i) ≥ p^e.
```
For an integral histogram, the two banks agree exactly iff at least one h_i is zero mod N. Indeed, evaluating at one primitive N-th root proves necessity, and the vanishing factor proves sufficiency.

For the mod-p statement, over the algebraic closure X^N−1=(X^m−1)^(p^e). At an m-th root ζ of order f the i-th factor has order of vanishing p^v_p(h_i) if f divides h_i, and zero otherwise. The minimum total order is attained at any primitive m-th root, since every other root's order divides m. This proves the criterion. Thus the prime-to-p clock is the root-of-unity filter, while the p-power clock determines how much vanishing is needed; replacing the whole clock by its prime-to-p part loses the threshold.

## Prime-size clock: exact higher digit

Suppose N=p and no h_i is divisible by p. Write d=s(p−1)+r with 1≤r≤p−1. The largest common p-power dividing the signed counts is **exactly p^s**. After dividing by it the first visible digit has at least r+1 nonzero residue bins. At r=p−1 all p bins have the same nonzero discrepancy mod p.

Here is a direct integer-lift proof. Put Y=1−X. Expanding (1−Y)^p=1 gives Y^p=pY U(Y) in the integer group ring, with U(0)≠0 mod p. Each factor is Y Q_i(Y) with Q_i(0)=h_i. Iterating the relation gives
```
 D=p^s Y^r U(Y)^s ∏ Q_i(Y).
```
After dividing, the mod-p ring is F_p[Y]/(Y^p) and the displayed factor has exact Y-order r. To prove the number of occupied bins, represent the normalized histogram by a polynomial in X of degree <p. If it has w terms with nonzero coefficients and w≤r, apply (X d/dX)^j at X=1 for j=0,…,w−1. All the readings vanish, but the resulting w-by-w matrix on the nonzero coefficients is a Vandermonde matrix on distinct exponents mod p. This is impossible. At r=p−1, the polynomial is a nonzero multiple of (1−X)^(p−1)=1+X+…+X^(p−1) mod p, proving uniformity.

At p=2 every normalized difference is therefore hidden through d−1 multiplicity bits (divisible by 2^(d−1), not by 2^d), despite opposite terminal residues for the two banks. These are separate observables. The two-tap Rule 90 factor can vanish modulo 2, even though the underlying signed state remains fully separated. This is complementary to the [positive convolution grid-hole bound](https://github.com/eliottcassidy2000/math/blob/aebb8d25712f5a3fc9e00a0d89c401e6d3797d44/research/ramanujan_gilbreath_odd_zero_full_codebook_exponential_slack.md), whose positive counts cannot cancel.

## Actual prime replay and scope

The eight verified consecutive-prime windows in the source trade have normalized reading (10−apex)/3. Their even-minus-odd histogram on the 3-clock is (0,−3,3). It vanishes in the first ternary multiplicity digit but not the second, as predicted by d=3, p=3, s=1, r=1. No new prime realization assumption is used for that example; arbitrarily large cubes here are constructions on integer tapes, not consecutive-prime configurations, absolute shtukas, or bounds at the Gilbreath wall.

Exact replay checked 100,776 three-tap combinations on mixed clocks up to 18, and 8,100 prime-clock products (up to 45 taps) for content, minimum bin support, and the uniform column. A next application is to check a marked Hamilton-path generating function for literal commuting two-bank differences before importing the ring calculation; a path count alone need not give that factorization.
