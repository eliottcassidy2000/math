# Averaging the joint Pollock law over center ratios

The [fixed-ratio valuation law](https://github.com/eliottcassidy2000/math/blob/fc04671b4a3a2af09a1d59c1ca5158627ad048c2/research/shannon-pollock-joint-target-valuation-law-arbitrary-center-ratio.md) gives the joint target density at each admissible 1:k with a zero quartet norm. Choosing k uniformly in the p-adic integers subject to (k+1)(k²+3k+1) being a unit gives an explicit mean. At p=7 it is **1350979/2520900 ≈ 53.5911%**, rather than the 30.3333% at the specific ratio 1:3. The difference is from sampling the ratios, not from obtaining more targets at ratio 1:3.

## Closed mean

Let p≥5, E=k²−k+1, e=v_p(E), and h=v_p(w) for the shared index sum w. Use Shannon's notation q=p^−3, b=(p−1)/(p gcd(3,p−1)), L=b/(1−q), C_even=(2p+χ_p(−3))/(3p), C_odd=b+p^−2. Put
```
a_p = (p−2−χ_p(5))/p,
n = 1+χ_p(−3),
W = (1−p^−1)/(1−p^−4).
```
Here a_p is the admissible ratio mass and n is the number of simple roots of E modulo p. The E roots are admissible: E(−1)=3, and the difference between k²+3k+1 and E is 4k, so a common root is impossible at p≥5. At a simple root the e≥1 stratum has mass (1−1/p)p^−e per root. The remaining admissible e=0 mass is a_p−n/p, strictly positive. Averaging the fixed-ratio law and summing the odd/even geometric series gives the exact conditional mean
```
L + (W/a_p) [
   (a_p−n/p)(C_even−L)
   + n(1−1/p) ((C_odd−L)/p + (C_even−L)/p^5)/(1−p^−5)
].
```
The conditional probability of an odd coefficient depth is n/((p+1)a_p); in particular it is exactly 7/24 at p=7. When n=0 the whole correction from rare e≥1 ratios vanishes, but the w-averaging factor W remains.

## Sharp finite-precision rate

The finite mod-p^N joint proportion for a uniformly chosen admissible ratio is above its limit and differs from it by **Θ_p(p^(−4N/3))**. Here is why each exponent occurs. Set R=h+floor(e/2). In an even-depth fiber the digit law is completely decided once N≥3R+1; in an odd-depth fiber it is decided once N≥3R+2. At any earlier precision, all *nonzero* residue cylinders are still decided, by their valuation and cube leading digit. Only the zero cylinder can contain both live and dead higher digits, so the excess of the finite proportion over the limiting measure in that fiber is at most p^−N.

Consequently the mean excess is at most p^−N Pr(R≥ceil((N−1)/3)). The independent geometric law for h and the simple-root decay for e give Pr(R≥m)≤p^−m E[p^floor(e/2)]=O_p(p^−m). For the matching lower bound restrict to e=0 and h=ceil(N/3). This stratum has measure comparable to p^−N/3. In each such fiber the zero cylinder certainly appears at level N but its limiting occupied mass is C_even·p^(−3h), at most C_even·p^−N with C_even<1. Thus its excess is at least (1−C_even)p^−N. Combining both sides proves the stated rate, not just convergence by compactness.

The finite image is the reduction of the p-adic image because the normalization uses units at every admissible ratio, and integer lifts of finite parameter choices already realize the same first N digits. The nonadmissible denominator classes are deliberately not counted. This is a local same-indices/zero-norm statistic, not a prevalence result for global paired figurate representations.

## Exact four-level check at 7

Enumerate the admissible k and all w modulo 7^N, and cache the image size of z³+Bz for each encountered B. This independently gives the following integer counts (congruent ratio classes counted separately):

| N | admissible joint triples | total triples with admissible ratio |
|---:|---:|---:|
| 1 | 174 | 294 |
| 2 | 54390 | 100842 |
| 3 | 18544638 | 34588806 |
| 4 | 6358333002 | 11863960458 |

The four finite proportions are about 0.591836735, 0.539358601, 0.536145654, 0.535936800. The limiting fraction is 1350979/2520900.
