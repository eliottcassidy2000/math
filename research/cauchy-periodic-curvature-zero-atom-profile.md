# The atom/zero derivative identity tests the within-cell decline

[Euler's derivative identity](https://github.com/eliottcassidy2000/math/blob/41ab244802ee396a2924de55abfc47714d992e0c/research/euler-gilbreath-cell-zero-atom-exact-derivative.md) relates the two cell-scale limits in the Gaussian model. A periodic control separates the uniform-density input from reflection symmetry, a conserved cell mass, and a fixed jump. Compare [Hardy's cell-summary obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/dd3786723ab44b3a7eb8bcb9551731ad6f48ca85/abstract-concepts/gilbreath-cell-moments-do-not-locate-tail-zero.md).

Take a positive smooth density c on (0,1) of mass 1. Put one atom of mass +1 at every integer, with negative decline density c(x−floor(x)) between the atoms. Weight by exp(−λx), λ>0. Let t(λ) be the fraction of the atom at 0 that cancels the open tail at 0; let d(λ) be the backward distance from 0 to the earlier smooth zero. Set Z(λ)=∫_0^1 exp(−λx)c(x)dx. The exact laws are
\[
t(λ)=\frac{Z(λ)-e^{-λ}}{1-e^{-λ}},\qquad
\int_0^{d(λ)}e^{λr}c(1-r)\,dr=1-t(λ).
\]
The first sums the future atoms and smooth intervals as geometric trains. The second spends the residual of the atom on the smooth strip just before it. Since 0<t<1 and the integral at d=1 is greater than 1, the smooth zero exists and is unique. For the uniform density both equations reduce to Euler's identity (λd)'=t.

## Reflection and the barycenter do not imply the derivative identity

The atom fraction strictly decreases for every such density: it averages the functions (exp(λ(1−x))−1)/(exp(λ)−1), strictly decreasing in λ for 0<x<1. The logarithmic derivative has this sign because y/(1−exp(−λy)) is strictly increasing in y>0.

But even a reflection-symmetric density with the Gaussian centroid can fail (λd)'=t. Take c(x)=6x(1−x). Then t(0)=d(0)=1/2 by symmetry, and expansion at zero gives
\[
t'(0)=-\tfrac12 E[X(1-X)]=-1/10,\qquad
d'(0)=\frac{-t'(0)-\int_0^{1/2}r c(1-r)\,dr}{c(1/2)}
       =\frac{1/10-5/32}{3/2}=-3/80.
\]
Hence (λd)'=1/2−3λ/40+O(λ²), while t=1/2−λ/10+O(λ²). The two controls have the same average slope, centroid, and atom; the distinction is how the decline is distributed **inside** the cell.

## What can actually be recovered

Knowing t as an exact function on any open interval of positive weights recovers Z, hence c: two matching transforms agree analytically, all their moments agree, and polynomial approximation on [0,1] separates finite measures. Then the second displayed equation recovers d. This is an exact reconstruction, not a numerical stability guarantee. It differs from [two power-weighted tangent ledgers recovering one analytic lane](https://github.com/eliottcassidy2000/math/blob/fbec304ce2c84ef21fadd766b7932ba5e5bad6dd/research/erdos-gilbreath-two-weight-tangent-ledgers-identify-lane.md): our observations range over an interval of exponents and the unknown is a periodic decline profile.

No prime-data claim is made.
