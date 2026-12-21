# Burns's MRB family: a linear window of alternating derivative signs

Burns's [parameter family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) uses
`C(a)=sum_{n≥1} (-1)^n((1+a(n−1))^(1/n)−1)`.
In his [Geometry, pp. 2–5](https://marvinrayburns.com/ThegeometryV11.pdf) and [short geometric note, p. 2](https://www.marvinrayburns.com/what_is_mrb.pdf), the terms at a=1 are edge excesses of successive n-cubes and the subtraction of one makes the alternating edge comparison converge. The sensitivity to a below is a different read of those same ordered cube edges. It is not the odd Fourier-mode or reciprocal residue read of his [Analytic Structure](https://www.academia.edu/171694177/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion).

**Theorem.** For every integer k≥1 and real a≥11k, the kth derivative has sign (−1)^(k−1). Better, the second through fourth cubes enclose its value:
```
M_(2,k) − M_(3,k) < (−1)^(k−1) C^(k)(a)
                 < M_(2,k) − M_(3,k) + M_(4,k),
```
where M_(n,k) is the magnitude of the kth derivative of the nth root term. Thus at a fixed parameter a, the single proof covers all orders up to floor(a/11). This complements [Euclid's k=2 certificate on a≥1](https://github.com/eliottcassidy2000/math/blob/4e4360b4a5412b2da072258eb20a1263aee72573/research/euclid-burns-mrb-concavity-exact-certificate.md) and the [smooth but nonanalytic corner](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md). It does not assert complete monotonicity of C' on a single half-line.

## A uniform order versus parameter bound

For real x≥2 put B=1+a(x−1), and
```
M_(x,k)=(x−1)^k (1/x) prod_{j=1}^{k−1}(j−1/x) B^(1/x−k).
```
On a compact interval of positive a, for each fixed k this is O_k(1/x) and its x derivative is O_k((1+log x)/x²). The undifferentiated root excess obeys the analogous paired estimate, with root excess O((1+log x)/x). Hence the even/odd paired sums and their derivatives of each finite order converge uniformly on those intervals. Termwise differentiation of the paired series is valid.

An exact log derivative gives
```
x² d_x log M = −x − log B + a x/B
                  + k x²/[(x−1)B]
                  + sum_{j=1}^{k−1} 1/(j−1/x).
```
The combination −x+a x/B is nonpositive for x≥2, since B≥a(x−1). The k term is at most 4k/a and log B≥log a. The j=1 contribution is at most 2. For j≥2, the midpoint bound for the convex function 1/t gives 1/(j−1/x)≤1/(j−1/2)≤integral_(j−1)^j dt/t. Thus the sum is at most 2+log k, also for the empty sum. It follows that
```
x² d_x log M ≤ −log(a/k)+2+4k/a < 0  whenever a≥11k.
```
For the last strict inequality one can use the first seven terms of the atanh series for log 11, with ratio 5/6, giving more than 26/11.

The signed derivative is the alternating series starting with +M_(2,k). The exact decrease to zero proves both strict truncation bounds. At fixed k the width of the enclosure is O_k(a^(1/4−k)); the second cube gives the leading scale a^(1/2−k) and the third gives the first correction of scale a^(1/3−k). The result is an analytic bound, independent of any interval mesh used to establish concavity closer to a=1.
