# Two-color digit histograms: exact mixing at every prime-power wheel layer

The [three-color second-wheel theorem](https://github.com/eliottcassidy2000/math/blob/7b5e7225e3a9010c3b205624815a29789ee98eb3/research/hardy-ternary-histogram-second-wheel-exact-obstruction.md) uses the first ternary refinement of the digit-sum register. For two digit colors, **all layers up to the base's p-adic precision** have a closed formula.

Let p^k divide b−1. Fix an upper word of length n divisible by p^k, containing j copies of digit v and n−j copies of digit u, with p not dividing v−u. Allow leading zeros, and optionally fix any suffix below the word. The varying word gives p^k formal lifts of its fixed residue mod b−1, indexed modulo p^k. Up to a common translation and relabeling by a unit, the number of words in lift a is exactly
```
N(a) = p^(−k) Σ_(0≤h≤min(k,v_p(j))) binom(n/p^h,j/p^h) c_(p^h)(a),
```
where c_m(a)=Σ_(t mod m, gcd(t,m)=1) exp(2πita/m), c_1=1, and v_p(0)=∞. In particular:
* Uniformity at every layer holds iff p does not divide j.
* More generally the lift counts depend **exactly** on the lowest min(k,v_p(j)) lift digits. Higher digits are uniform conditional on those. The dependence is not inferred solely from a count of potentially nonzero Fourier modes: the coefficient of exact conductor p^h is nonzero for every h≤min(k,v_p(j)), so the period cannot be shortened.
* These are exact integer counts, not assertions about actual twin primes.

## Proof

Since p^k|b−1, the quadratic and higher terms of the binomial expansion give b^i≡1+i(b−1) mod p^k(b−1). Fixing the suffix adds a constant, and its shift of the upper block only multiplies the resulting lift address by a p-adic unit. The two-color address thus reduces to the sum of j distinct positions from {0,…,n−1}, modulo p^k.

A character of conductor p^h has phases cycling over all p^h roots of unity, each n/p^h times. Its sum over all j-subsets is the coefficient of z^j in
```
(∏_(a mod p^h)(1+ω^a z))^(n/p^h) = (1−(−z)^(p^h))^(n/p^h).
```
This is zero unless p^h|j. Otherwise it is binom(n/p^h,j/p^h) times (−1)^(j+j/p^h). For odd p that sign is always positive. For p=2 the only surviving possibly negative sign is at h=v₂(j)≥1, and translating the lift address by j/2 when j is even corrects the sign: every lower-conductor character is then unchanged, while conductor 2^v₂(j) gains a minus sign. For j odd only the zero character survives. Fourier inversion now proves the formula (including the stated translation). The same calculation works at each lower layer without an independence assumption.

For example b=10, n=9, j=3, u=0, v=1 gives nine lifts from mod 9 to mod 81. After indexing by the position sum the counts repeat (10,9,9) three times. For b=17, n=16 and j=4, the analogous dyadic register depends on exactly two of the four lift digits, so the higher two digits are truly uniform within each of the four lower classes. This is a wheel model for a fixed histogram; it supplies no prime weights.
