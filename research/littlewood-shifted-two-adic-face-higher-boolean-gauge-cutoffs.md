# Shifted 2-adic face integrality narrows the quintic and higher slab gauges

This extends [Euler's integral missing-face read](https://github.com/eliottcassidy2000/math/blob/7c853198155ea2dfda772eecd8b24880eca435e2/research/euler-prime-power-gauge-obstruction-without-a-junta.md), [Shannon's prime-power normalized face](https://github.com/eliottcassidy2000/math/blob/a20d1a364178533b22f3386fd99b1621bd5a346b/research/shannon-normalized-face-prime-power-divisor-gauge-obstruction.md), and [Hardy's Pascal degree ceiling](https://github.com/eliottcassidy2000/math/blob/b3d11d2e464e0a9b596eacc366f26a9018e15f91/research/hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md). The pure cubic case is independently [closed at 3 and 5](https://github.com/eliottcassidy2000/math/blob/a34fd7aa650f0bd0642ffa07e5a15fa819df666b/research/erdos-halfweight-fifteen-no-cubic-gauge.md); this note targets the next layers.

Let f be a ±1 function of pure Johnson degree d on the middle m-of-2m slice. Let a≥0 with 2a+1<d and put v=m−a. Then either condition excludes f:

* some odd prime power q exactly dividing v has q>2d;
* v has exact two-part q=2^b with **d<2q**.

The second condition uses integrality, not a square read, and doubles the usable 2-adic degree threshold compared to just reducing the square after a 2-adic constant-term read.

## Shift the slice without losing its zero mean

Fix any a labels to one and a+1 other labels to zero. This indicator has degree 2a+1<d. Orthogonality to it forces the restricted mean of f to vanish. The remaining slice is exactly v-of-(2v−1), so the normalized monomial mean of degree j is
```
M_j = (v)_j / (2v−1)_j .
```
For odd primes the earlier criterion now applies at v (not only at m). The restriction need not remain in a pure eigenspace; its zero mean is the only part used.

## At two, use the integral indicator

The function G=(1+f)/2 is integer-valued on the original slice and has real polynomial degree at most d. By the integral Bier basis it has an integral multilinear polynomial of that degree. Restrict this representative to the smaller face. Its normalized mean there must be 1/2.

Write v=q t with q a power of two and t odd. For 1≤j<q, v2(M_j)=v2(q)−v2(j)>0. At j=q the valuation is zero. For q<j<2q, provided j≤v, the same cancellation applies except at the interior index q: v−q gains v2(t−1)≥1 while 2v−q gains none. Thus v2(M_j)=v2(q)−v2(j)+v2(t−1)>0. If j>v the monomial vanishes anyway. Every mean through degree 2q−1 is therefore a 2-adic integer. An integral polynomial of degree d<2q cannot have mean 1/2 there. For odd t≥3 the first bad monomial is exactly at j=2q (valuation −1), so integrality of individual moments does not continue one more step in general.

This is a shift of the face, not a shift of the degree or the kernel. It exploits the fact that the function mapping ±1 to 0 or 1 has an integral polynomial representative before taking its mean.

## The first higher layers

At a=0 the prime-power test forces odd m to divide the odd part of lcm(1,…,2d). Intersect that list with Hardy's ceiling d≤2m+1−2^L, for L the binary length of m, and then test the shifted faces above:

| Pure degree | Half-weights after the unshifted face and Pascal ceiling | Half-weights still possible after shifted faces |
|---:|---|---|
| 5 | 7, 15, 21, 35, 45, 63, 105, 315 | **7, 15** |
| 7 | 42 candidates | **7, 11, 15** |
| 9 | 86 candidates | **13, 15** |

For example m=21, d=5 passes every odd unshifted prime-power test and even passes the ordinary square-read condition on the first shifted face. Fix one in and two out: v=20 has q=4, and d=5<8, so integral mean 1/2 is impossible. This is a separate obstruction from the m=15 cubic closure. Survivors in this table are not asserted to exist.

The arithmetic check only requires factoring the small list of divisors and the permitted shifts a. The moment proof works at arbitrary size and does not invoke support enumeration or a primality assumption.

## The even cubic remainder closes too

[Erdős's derivative and normalized-face reduction](https://github.com/eliottcassidy2000/math/blob/7233501865c0077aecdf387d89eb9c40f4de0bbc/research/erdos-cubic-gauges-even-halfweight-reduction.md) leaves only even half-weights 6, 10 and 12 for a pure cubic Boolean function. Each is excluded by the integral-indicator obstruction with a=0: for any even v the two-part q is at least 2, so degree 3 is strictly less than 2q. Hence the pure cubic Johnson layer contains a Boolean sign at precisely half-weights 3 and 5 across **all** half-weights. This does not require that the even-slab sign kernel be the same as the odd-slab kernel.
