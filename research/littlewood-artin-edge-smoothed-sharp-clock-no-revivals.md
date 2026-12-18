# A sharp integrated Artin clock with no off-grid revivals

The [sharp three-port clock](https://github.com/eliottcassidy2000/math/blob/4e3680b37ca51a1e85d977939361a7eeaf35cc69/research/weil-positive-artin-clock-diagonal-sharp-integral-budget.md) attains integrated equality with an equal lottery over three vertices. That lottery has extra frequency revivals. These are not necessary: a vertex–edge mixture keeps exact integrated equality while giving uniform prescribed-band suppression on the same grid.

Fix the grid h=1/M, and a step length D=Kh, K>=1. Use barycentric clock coordinates (X,Y,Z) with X+Y+Z=D. With probability 1/2 choose one of the three vertices uniformly. Otherwise choose one of the three edges uniformly and split D between its two occupied coordinates using U uniform on {0,h,...,Kh}. (The actual observed time pair is X,Y; Z is the unused time.)

## The budget remains exact

The law is symmetric in its three barycentric coordinates. For any one coordinate the atom at zero is
```
(1/2)*(2/3) + (1/2)*(1/3 + (2/3)/(K+1)) = 1/2+1/(3(K+1)).
```
Its probability-generating polynomial is therefore zero-free on the closed unit disk by the strict triangle inequality on its constant term. The [grid zero-deficit identity](https://github.com/eliottcassidy2000/math/blob/7a8d3555466d5f52e94778188ba0e420a44b927e/research/hardy-artin-grid-clock-exact-zero-deficit.md) gives J(X)=J(Y)=J(Z)=πD/3. Since Z=D−X−Y, this is the desired third slice. Convolution of independent such steps with lengths totaling N adds log suppression and preserves all three equalities, with the same grid and time cap.

## The prescribed bands receive actual suppression

Writing (u,v,0) for frequencies on the three coordinates, a uniform edge step on endpoints with frequencies a,b has multiplier exp(i b D) φ_U(a−b). For δ<=|a−b|<=Ω, take M>=max(2,Ω) and K+1>=2πM/δ. The geometric-series formula and sin t>=2t/π on [0,π/2] give |φ_U(a−b)|<=1/2. If even one of |u|, |v|, |u−v| lies in this range, that edge has weight 1/6 in the mixture, and every other term has magnitude at most one. The full multiplier is at most **11/12**. Its modulus is one only at (u,v) in (2πM Z)^2, because the support contains the origin and both unit-grid axis points. Thus all nongrid revivals of the corner-only clock disappear.

Allocate step lengths by the [multiscale schedule](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md), using K_i=ceil(2πM/δ_i)−1 for the individual lengths. Rounding the number of steps down gives a uniform bound of the form C exp(−c N w_i δ_i) on each band i. Product with a short extra edge-smoothed step can consume any unused integer number of mesh slots without affecting the previous suppression and while restoring exact integrated saturation at the full grid window. This attains the multiscale order with no integrated budget deficit. It does not establish the sharp band constant or say anything about locations of Artin zeros.
