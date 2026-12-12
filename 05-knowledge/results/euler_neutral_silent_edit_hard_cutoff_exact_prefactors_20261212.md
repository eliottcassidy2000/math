# Exact integer-edge laws for the neutral silent-edit hard cutoff

The [neutral-palette rate theorem](https://github.com/eliottcassidy2000/math/commit/cf227f0702eba657fe9d9c2c5206ec9603b53057) finds a genuine support cutoff for q>=6. Here are the exact leading probabilities on the two sides of that single integer boundary. Let f be the number of reversal-fixed colors, 1<=f<q, alpha=q−1, p=alpha/q, and C=2n−3 the largest transposition edit count.

For k=C−j with fixed j>=0, put h=1 when j is even and h=0 when j is odd, and b=floor(j/2). Then
```
Pr(silence at k) ~ (n²/2) * w_h * p^(n−2) * n^b/(b! alpha^b),
w_1=1−f/q, w_0=f/q.
```
The exact leading summand before asymptotic simplification is C(n,2) w_h C(n−2,b) p^(n−2−b)(1−p)^b. The closing color reveals whether the support's swapped pair itself was edited; one step on this ladder changes that color sector, and every second step opens a new free outside exception.

For k=C+1+j with fixed j>=0, use
```
G(z)=(1+3 alpha z²+alpha(alpha−1)z³)/q²,
z_*=(2/(alpha(alpha−1)))^(1/3),
V=(z d/dz)^2 log G(z) at z_*,
J=2 log z_* − log G(z_*).
```
Then
```
Pr(silence at k) ~ n^(5/2) exp(−nJ) *
                   G(z_*)^(−2) z_*^(2−j) / (6 sqrt(2*pi*V)).
```
In particular the ratio of the first probability above the cap to the last below it is asymptotic to
```
sqrt(n) exp(−n(J+log p)) *
 p² G(z_*)^(−2) z_*² / (3(1−f/q) sqrt(2*pi*V)).
```
The exponent gap is strictly positive for q>=6 by the rate theorem. This is not a logistic crossing with a log-n recentering: the old move has stopped existing. The parity sawtooth below the cap, and its dependence on the neutral alphabet, disappear in the span-one triple above it.

## Why the prefactors and union are exact

A transposition's outside comparisons give 2 Bin(n−2,p); the closing pair independently gives h with probabilities w_h. Thus its cap and both parity sectors hold literally. For distinct transposition supports, the two outside mismatch indicators at any vertex are independent even when the supports share one endpoint: condition on that endpoint's uniform color. Their near-cap joint event has exponent at least twice the transposition rate, after exposing the O(1) internal comparisons. Thus Bonferroni sums the individual probabilities with exponential relative error. Other support types have a strict rate gap by the rate theorem, with growing supports already excluded by the full orbit estimate.

A triple's internal three-comparison orbit is untwisted (read arcs in cyclic order), so it contributes the same G as each exterior row. The complete generating function is G^(n−2), with span one. The inverse permutation gives exactly the same distance, so count the support triple once. Saddle at z_* where the tilted mean is two; after tilting, k−2(n−2)=2+j is bounded. The lattice local limit yields the indicated factor without a span-two multiplier. Two distinct triple supports have exponentially negligible overlap: for an outside row, the two three-cycle mismatch sums f_1,f_2 induce distinct tilted laws, since their centered comparison indicators are pairwise orthogonal for independent uniform colors and their edge sets differ. Cauchy–Schwarz therefore gives a strictly subunit affinity E exp(t(f_1+f_2)/2)/G(exp(t)) at t=log z_*≠0. Raising to n−O(1) absorbs all polynomial label choices and the lattice prefactor. Larger supports have a strict rate gap near two. This extends to k=2n+o(n) on the triple side by tuning the saddle to k/(n−2), but the constants displayed above are for fixed j.
