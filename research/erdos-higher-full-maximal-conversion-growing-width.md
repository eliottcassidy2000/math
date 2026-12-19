# Sharp growing-width conversion for every fixed fullness threshold

Fix r≥2. Let C_(k,r) maximize B_r(∏_(i<k)(n+i))/∏_(i<k)B_r(n+i) over all starts, with B_r retaining whole prime powers of valuation ≥r. Then, as k→∞,
```
log C_(k,r) = k log k  + [(r−2)−Σ_p log(p) ((r−1)/p^r + 1/(p^(r−1)(p−1)))] k + o(k).
```
At r=2 this recovers the [powerful-part conversion constant](https://github.com/eliottcassidy2000/math/blob/01d2d5c029eaa681cd0b5222fa24e77f3a47dde0/research/erdos-powerful-block-growing-width-sharp-conversion.md). This is for fixed r and increasing width, complementary to the [large-r factorial regime](https://github.com/eliottcassidy2000/math/blob/829e7d774380747f7af1c80b303e4525303d05bd/research/erdos-367-higher-full-strong-constant-factorial-regime.md).

For the proof put x=k−1. Primewise maxima assemble by CRT. At p≤sqrt(k), for all sufficiently large k depending on r, at least r terms are divisible by p, so the aggregate meets the threshold. Write N_a for the number divisible by p^a. The exact local exponent is Σ_(a=1)^(r−1) N_a−(r−1)N_r. Since N_a=k/p^a+O(1), its maximum differs from ceil(k/p) by
```
k[Σ_(a=2)^(r−1) p^(-a) − (r−1)p^(-r)] + O_r(1).
```
At p>sqrt(k), there are at most ceil(k/p)≤p multiples of p. For all but a bounded number of primes within distance 2 of sqrt(k), that count is strictly less than p. Conditional on a start mod p attaining that count, varying the next digit avoids all p² hits. For r=2, avoiding p² hits gives the exact optimum. For r≥3, however, maximizing uses rather than avoids the extra digit, and the baseline keeps all primes p≤x:
```
local max = ceil(k/p)+(r−2)   for sqrt(k)<p≤x.
```
Indeed there is at most one p² hit; choose an occurrence among the maximum number of p-multiples (≥2) and give it exactly valuation r−1, using the free higher digit. The formula also holds at r=2, by avoiding p² hits (the possible boundary cases where avoidance fails cost O_r(log k) and are harmless). These facts give
```
log C_(k,r) = k log k + [(r−2)−c_r]k+o(k),
c_r=Σ_p log(p)[(r−1)/p^r + 1/(p^(r−1)(p−1))].
```
To see this, sum the baseline ceil(k/p)=1+floor(x/p) for p≤x, then use log(x!), the higher-power prime contributions to its factorial, and the prime number theorem. For the small-prime correction the O_r(1) errors cost O_r(sqrt(k) log k), and the omitted tail of the convergent correction series costs O_r(sqrt(k) log k). Subtracting that correction from the factorial's higher-power series leaves exactly c_r. The added r−2 for the large primes contributes (r−2)k+o(k). This is a worst-class conversion cost; it does not imply that any specified short window contains a maximizing start or prove the pointwise conjectures.
