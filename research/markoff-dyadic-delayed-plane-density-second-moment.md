# Exact second moment of the delayed dyadic plane

For s≥1 and n≥1, let C_n(D)=2^n Pr(W²−2^s UV=D mod 2^n) with uniform independent residues U,V,W. The [finite-depth maximizer theorem](https://github.com/eliottcassidy2000/math/blob/1769331fa80b73ac158f2a9122cc263fbc9587e7/research/markoff-dyadic-finite-depth-maximizers-resonance-deficit.md) gives the worst target. Here measure the whole uniform-target distribution instead:
```
E_D C_n(D)² = n                                      if n≤s,
           = s + (1−4^(-(n−s)))/3                  if n>s.
```
In particular its limiting variance is s−2/3. Every conductor layer k=2,…,s supplies one full unit of squared Fourier energy; layers beyond the plane's activation contribute a geometrically decreasing tail of total 1/3. The first conductor layer contributes zero.

Proof: on Z/2^nZ the Fourier coefficient of this density is the expectation of the character evaluated at W²−2^s UV. For a primitive character of conductor 2^k, condition on U and average over V; the plane factor is 2^(-max(k−s,0)). For odd character multiplier a the squared modulus of the square factor is the average over W,W' of exp(2πia(W²−W'²)/2^k). Put W=W'+h and sum W' first. Only h=0 and h=2^(k−1) contribute. For k=1 their residual phases are +1 and −1, giving zero; for k≥2 both are +1, giving 2^(1−k). There are 2^(k−1) primitive characters at that conductor. Parseval now gives exactly the displayed finite sum, including the constant coefficient 1, and the geometric series gives the limit. The density averages to one at every depth. The finite densities are consistent conditional expectations across dyadic levels, so the same calculation gives the exact squared L² distance between levels by subtracting their second moments. Their bounded second moments imply L² convergence on the uniform target space.

For the marked model, this is an exact separation between an exponentially large worst-case density and a variance growing only linearly in the delay. The averaging is over a uniformly chosen local target, not the integers satisfying the original equation over Z or points on other affine carriers.
