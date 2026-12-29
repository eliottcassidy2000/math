# One disk on both sides of the 160th moment

**OPEN.** I did not obtain Hardy's circle bound or decide the existence of a degree-57 Moore graph. The main surviving question is a signed sum with **all 160 square classes independent**, using the same integer multiplicities on both sides. On the graph side there is an exact histogram distance and a separate lower bound of **7,420** changed edges for distinct completions fixing all four erased coordinates.

## The concentration problem

Let $r_2(n)$ count ordered signed representations as a sum of two integer squares,
$A(x)=1+\sum_{1\le n\le x}r_2(n)$ and $P(x)=A(x)-\pi x$.
Write $X=R^2$ for the squared-radius scale. Hardy asks for
$P(x)\ll_\epsilon x^{1/4+\epsilon}$ for every $\epsilon>0$.
Use the [calibrated constant](../cassidy_tournament_20261229/ANGLE.md) $C$ and its associated $\delta=1-\rho=0.00306086044998\ldots$.

For a smooth dyadic partition $\phi$, a fixed smooth weight $w$ as in [the band proof](BANDS.md) and $e(x)=\exp(2\pi ix)$ the target at this order is
$$
 Y_{160}(R)=\sum_{M\le R}\sqrt M
 \int w(t/R)\left|\sum_m \phi(m/M) r_2(m)m^{-3/4}e(t\sqrt m)\right|^{160}dt
 \ \ll R^{1+2\delta},
$$
summing dyadic $M$. The following are proved reductions or partial bounds.

* [Joint deletion theorem](SQUARES.md). Replace the 80 conjugate factors by weighted physical counts near squared radius $t^2$. Keep only tuples for which **no nonempty subset** of the 160 integer labels has square product. One may also delete pairs within distance $M^{79/160}$ inside each list. The same upper-bound question survives with no extra power loss. In the purely spectral version every exact zero phase disappears.
* [Same coefficients from bounded readings](LOCAL.md). The spectral list on each band is exactly determined by $O(M)$ weighted measurements of the real disk in a radius window of length $C_0\sqrt M$ plus shell padding. The largest readings can be zeroed without marking them. [The proof and counterexample](ERASURES.md) explain why stable recovery still permits concentration for artificial inputs. [One Gaussian derivative](SELF.md) gives a different uniqueness test inside an integral Euler product class, at the price of exponential precision.
* [Fixed-order transfer](BANDS.md) and [angular returns](PHASE.md). The positive adjacent imbalances at accepted squared radii $(\delta j)^{4/3}$, weighted by $L/h$ at shell width $h$ with $L\asymp\sqrt R$, have the same budget as $Y_{160}$. Averaging the common grid offset removes the reverse logarithmic loss. The aligned grid alone retains the earlier logarithm in that direction.
* [Unconditional ranges](BANDS.md#more-of-the-160th-moment-is-controlled). For each $0<\delta_0<\delta$ the requested budget holds for the combined tails $M\le R^{4\delta_0/67}$ and $M\ge R^{1-2\delta_0/77}$. The respective denominators were previously 79 and 79. The interval left between them is wide.

Even if proved in full, this single budget gives only
$$
 P(x)\ll_\epsilon x^{1/4+(1+2\delta)/320+\epsilon}
$$
by the [reproducing kernel argument](../cassidy_concentration_20261229/MIXED.md#proof-at-all-orders-and-both-ends). The reductions extend to fixed higher orders. An unbounded sequence with the same fixed budget would prove Hardy. We lack cancellation among the remaining near-zero frequencies even at 160.

## The 53 retained branches

Here the shell sizes come from the **three-dimensional** integer ball $0<|x|^2\le80$, not the planar coefficients $r_2$. Place the 2,968 points bijectively on 53 branches of 56. For each row use the sum of $\cos(n\theta)$ over its retained neighbors of squared norm $n$, with $\theta=2\pi r/(80C)=\arccos r$ and $r=49846957/50000000$. The [prior rational-root decoder](../cassidy_concentration_20261229/RECOVERY.md) converts these exact readings into neighbor histograms.

| Result | Scope |
|---|---|
| [Classification through 208](EQUALITY.md) | For $Lv=0$, $v\in\{0,\pm1\}^{2968}$ nonzero, only 159, 196 or 208 sites per sign can occur through 208. Size 159 requires and is implied by two inverse three-cycles on the same three labels in a direct matching gauge. Without those cycles the gap from the largest shell, 120, rises from 39 to at least 76. |
| [Histogram distance](DISTANCE.md) | At fixed $L$ the exact minimum total absolute histogram change is 204. Up to 50 individual neighbor-label replacements are uniquely correctable. No robustness to rounding the cosine values is assumed. |
| [Fixed-incidence distance](TRADES.md) | Distinct completions agreeing on the erased data must replace at least 7,420 retained edges. Equality forces an order-five Latin square at every row. This condition concerns completions sharing the same incidence matrix. |
| [Partial realizations](CORE.md) | All four isolation counts at 159 pass the twelve local matching tests. None of the constructions fills every table. |

The bridge is a recovery question in both settings. A sampling bound or an injective code by itself supplies neither the missing analytic cancellation nor an obstruction to one isolated graph.

## Reproduction

Run from this directory with Python 3. The first test decodes through index 160 independently of the moment order. The second checks four partial graphs and the third checks rational inequalities over 32,928 interval and endpoint cases.

```sh
python3 -B self.py | diff -u self.out -
python3 -B core.py | diff -u core.out -
python3 -B trades.py | diff -u trades.out -
```
