# Cubic noise barrier for oriented endpoint phase recovery

In the [endpoint bispectrum](https://github.com/eliottcassidy2000/math/blob/7050daa9f02a9eafccb6592002174775fb611a5b/research/wang-endpoint-bispectrum-orientation.md), after removing the common origin, W_h(δ)=r exp(-ihδ)-1, r>1, with δ in radians. The frequency-one energy and the imaginary bispectrum give, after affine scalings by known nonzero constants,
```
F(δ) = (cos δ, (1-cos δ) sin δ).
```
The worst-case oriented phase reconstruction error at bounded additive noise ε is **exactly order ε^(1/3)** in circle distance. This exponent cannot be improved even by replacing the two invariant measurements with *all complex reads in any fixed finite frequency bank*, if the report has no absolute phase origin.

## Upper bound and sharpness for the two reported numbers

Let u=cos δ, v=sin δ, and let (u',v') be another unit pair with their reports at distance at most η in max norm. Then |u-u'|≤η. If max(1-u,1-u')≤η^(2/3), both points lie O(η^(1/3)) from 1 on the circle. Otherwise divide by the larger of 1-u and 1-u' in the second report comparison. It yields |v-v'|≤2η^(1/3). The Euclidean chord distance and the circle distance are comparable, proving the bound (e.g. project noisy reports to the nearest valid report). For the pair δ=±t, the first reports are equal and the second differ by 2(1-cos t)sin t = t³+O(t^5), while the circle distance is 2t. This gives a matching worst-case lower bound.

## Why a fixed larger frequency bank does not help at the collision

A translation multiplies the h-th read by exp(ihb) for the same b at every h. Put c=r/(r−1) and use b=cδ. The representative
```
U_h(δ) = r exp(ih(c−1)δ) − exp(ihcδ)
```
has zero linear term for every h because r(c−1)=c. Therefore U_h(t)-U_h(-t)=O_r(|h t|³) for fixed h. For any finite bank the opposite oriented phases thus have translations whose complex read vectors differ by O(t³), hence the same noisy read can fit cases separated by order ε^(1/3). For banks containing h=1 and h=2 the invariant upper bound already attains this scale. Supplying the missing absolute origin is a different experiment.

The fixed-frequency endpoint asymptotic used in the [one-block profile](https://github.com/eliottcassidy2000/math/blob/cabd17653665b8a9940faeb6e0b5722c0c6de853/research/ramanujan_power_block_worst_arc_explicit_oscillation.md) has error O_h(N^(-theta)+N^(2theta−1)) in W_h: integrate by parts twice and then pay the quadrature error. Thus the two-read estimator has uniform angular error O(N^(-theta/3)+N^((2theta−1)/3)) in that idealized normalization. This is a stability guarantee, not a lower bound on the specific arithmetic error, nor an assertion about prime phases.

## What happens to the same witness with full frequency access

For the canonical matched translations above, in the unnormalized primitive norm with Fourier coefficients W_h/h² for h≠0, the squared difference between opposite phases is asymptotic to (4 pi c/3)|t|³. Indeed it is eight times the sum over h≥1 of [r sin((c−1)ht)−sin(cht)]²/h⁴. Rescale h by |t| and use a Riemann sum: the integrand vanishes quadratically at zero after division by h⁴ and decays integrably at infinity. Expanding the squares and using the elementary identity
```
integral_0^infty (cos(sx)−1+(sx)^2/2)/x^4 dx = pi |s|^3/12
```
gives pi c/6 for the remaining integral. The identity follows by two integrations by parts, or two derivatives in s and the elementary cosine integral. This is an explicit witness, not a claim that this translation minimizes distance in the full function norm. It explains why counting only a fixed number of frequency digits and measuring a whole function have different conditioning.
