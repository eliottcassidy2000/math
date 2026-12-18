# Deadline string zero-resolvent trace

For the [endpoint-mass deadline string](https://github.com/eliottcassidy2000/math/blob/c5e639af32770880489c2a6ade8961ae117432d5/research/gilbreath-capacity-optimal-deadline-spectrum-endpoint-masses.md), write m=dx+aδ_0+bδ_L and M=L+a+b. With energy ∫|f'|² and nonzero frequencies ω_j,
```
Σ_j 1/ω_j² = [L³/6+(a+b)L²/2+abL]/M.
```
At a=e−1,b=1 this is Σ_j λ_j/(1−λ_j) for the squared canonical correlations λ_j, different from fixed moments. Proof: in the energy space of m-mean-zero functions, the Riesz representative of f(x)−f(y) has derivative the signed indicator of the segment [x,y] and squared norm |x−y|. Expand in the energy-orthonormal eigenbasis φ_j/ω_j, with φ_j normalized in m. Integrate the resulting nonnegative series against m⊗m. Each squared difference of φ_j integrates to 2M. The unordered distance integral is the sum of interior-interior L³/6, endpoint-interior (a+b)L²/2, and endpoint-endpoint abL. This is a synthetic-channel trace, not a prime-gap estimate.
