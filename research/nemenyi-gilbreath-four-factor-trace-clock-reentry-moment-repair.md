# Four-factor CRT trace clocks: a sharper moment test for first width re-entry

Extend the [two-factor re-entry theorem](https://github.com/eliottcassidy2000/math/blob/844a25cebc52ee2f64e326c6d376ede6f2370bf4/research/euclid-gilbreath-all-two-factor-clocks-first-width-reentry.md). For the four period tuples listed below, **every choice of the primitive trace clocks** has first width re-entry at 2P−1 after its full period P. In the largest fixture the original two-factor moment inequality fails numerically at 794 complementary widths, but the recurrence's bound on runs of negative signs repairs it. This is a test for a specified formal clock, not a theorem for all four-factor tuples or for primes.

Let an even number of binary trace clocks have pairwise coprime odd periods p_i=2^(d_i)−1 with d_i≥2. Their XOR has signed total +1 over P=∏p_i. Write S_L for a length-L moving signed sum and M(L)=Σ_(i mod P) S_L(i)². As in the two-factor calculation, an intermediate width 2P−L passes exactly when S_L(i)≤1 for every i. No width below P passes by averaging; widths P and 2P−1 do pass. Width P+1 fails because the period has a negative sign. The other tests reduce to L between 2 and floor(P/2), by symmetry of the moment excess
```
E(L)=M(L)−L(P−L+1)=E(P−L).
```
For the improved test below, use the stated lower bound separately on the two halves.

## The exact moment and what to do at equality

For J a subset of factors put d_J=∏_(i∈J)p_i and w_J=(−1)^(number factors−|J|)∏_(i∈J)(p_i+1). Then
```
M(L) = Σ_J w_J D_(d_J)(L),
D_d(L)=d q²+(2q+1)t,    L=dq+t, 0≤t<d.
```
Indeed the signed autocorrelation at displacement x is ∏_i((p_i+1)1[p_i|x]−1) by CRT. The occupancy expression counts pairs of taps equal modulo d_J. It is independent of the primitive polynomials and phases.

Even **E(L)=0** excludes a passing width when 2≤L≤P−2. A passing window obeys (S_L+L)(S_L−1)≤0. Equality of its sum forces every S_L to be either −L or 1. Both must occur since the mean is L/P∈(0,1), but consecutive moving sums differ by at most 2 and those two values are L+1 apart. Thus the old strict moment test can be weakened to nonnegative excess. In the first three examples this already resolves every width.

## A forbidden sign run repairs negative excess

Let D=Σ_i d_i. The XOR bit sequence is annihilated by the product of the monic binary recurrence polynomials of the factors, of degree D. That polynomial takes value 1 at the argument 1, since no factor has root 1. Hence a block of D+1 all-one bits violates the recurrence, so every D+1 consecutive signs include a positive one. This supplies a lower window bound S_L≥−h where h=L−2 floor(L/(D+1)). If the complementary test passes, then (S_L+h)(S_L−1)≤0. Summing sharpens the moment upper bound by 2 floor(L/(D+1))(P−L). The following two estimates suffice for the fixtures:
```
for L≤P/2 with L≥D+1: improvement ≥P;
for L>P/2 with P−L≥D+1: improvement ≥2(P−L) floor(P/(2(D+1))).
```
For the largest fixture this latter quantity is at least 54 floor(P/54)>P−54. Thus the worst measured negative excess is decisively excluded on both sides; small or large complementary L with distance ≤D from an endpoint are handled by the original nonnegative test.

## Exact checks

```
periods              P         minimum E(L)  first minimizer   widths with E≤0 in first half
3,7,31,127           82677               0       20                  2
3,7,31,2047        1332597               0       20                  2
3,7,127,2047       5459349               0       20                  2
7,31,127,2047     56413273          −82824      868                794
```
For each of the first three cases the two equalities are L=20 and L=21. In the final case D=26; direct moment evaluation for 2≤L≤26 gives strictly positive excess (minimum four). On the remaining widths the run-based correction just proved is larger than 82,824. The first re-entry widths are therefore 165353, 2665193, 10918697, and 112826545 respectively.

Exact replay: expand the 16 pairs (d_J,w_J), loop L=2,…,floor(P/2), compute D_d(L) by division with remainder, and take the minimum and nonpositive count of M(L)−L(P−L+1). All products and sums for these four checks fit within exact binary integer arithmetic below 2^53 (or use arbitrary precision). This tests all primitive choices simultaneously via their common periodic correlations, without sampling or enumerating phase words.
