# A uniform entropy lower bound for every primitive strip

Combining the [real-chart dichotomy](./absolute-shtuka-projective-global-compactness-cusp-reduction.md) with a cumulative-totient moment inequality improves the unrestricted normalized second-order lower coefficient from about −2.070 to
```
−log(2π) = −1.837877…
```
The disk upper coefficient remains log(π/6)−1 = −1.647030…. The new constant does not settle which strip, if any, beats the disk.

## Cumulative totients

Write S_k=Σ_(j≤k)φ(j), T_k=Σ_(j≤k)φ(j) log j. For every k,
```
2T_k ≥ S_k log S_k.
```
It is equality at k=1,2. The first 29 cases can be verified with integers via the code below. For k≥30, count ordered coprime pairs ≤k. This counts 2S_k−1, and the pairs with both coordinates divisible by 2 or both divisible by 3 are not coprime. Inclusion–exclusion gives
```
2S_k−1 ≤ k²−floor(k/2)²−floor(k/3)²+floor(k/6)²
        ≤ (2/3)k²+(5/3)k.
```
Thus S_k ≤ k²/3+5k/6+1/2 < 4k²/11 < k²/e for k≥30. For s in [S_(k−1),S_k], the derivative of s log s is at most log S_k+1 < 2 log k. The added term 2(T_k−T_(k−1)) is exactly φ(k)·2 log k, proving the induction.
```python
from math import gcd
P, S = 1, 0
for k in range(1,30):
    p = sum(gcd(a,k)==1 for a in range(1,k+1))
    S += p
    P *= k**(2*p)
    assert P >= S**S
assert S == 270
```

## Entropy transfer

As in the [scalar Ferrers reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/31a3cdd98b4943acefb2ce09a98ad9735098451a/abstract-concepts/projective-strip-cheapest-rows-ferrers-scalar-reduction.md), a slope with total density s pays least by filling available rows in order of increasing j. The least **double** log-height cost W(s) is piecewise linear with W(S_k)=2T_k and W(0)=0. The vertex bounds and convexity of s log s imply W(s)≥s log s everywhere (including s=0).

For aggregate slope density f of mass one, the pair energy is the integral of the double log-height cost plus ∬f(t)f(u)log|t−u| dt du. Hence it dominates
```
∫ f log f + ∬ f(t)f(u)log|t−u| dt du ≥ −log(2π).
```
For the last inequality use the circle entropy bound as in the [moving-chart proof](./cauchy-projective-determinant-moving-chart-compactness.md), with t=tan(θ/2) and circle density g=π(1+t²)f. The chord is 2|t−u|/√((1+t²)(1+u²)). When adding entropy and log chord, the log(1+t²) terms cancel, leaving the constant log(2π) exactly. Finite strips may be minimized in centered saturated intervals, so all integrals in this transfer are finite. The bound is uniform over finite widths. The compactness dichotomy therefore gives the displayed lower bound for the unrestricted second-order limit.

The pointwise comparison alone cannot reach the disk constant: at density 1 or 2 the strip cost equals s log s, while the continuous polar fill costs strictly more at those densities. Any improvement that closes the remaining gap must use additional information about how the slope densities and their log interactions are distributed, rather than just a uniform additive comparison of the pointwise row prices.
