# Folded #935 phase mixtures are a circular convolution

In the [threshold model](https://github.com/eliottcassidy2000/math/blob/21bc8240416e1fa1280fbc27bc5b19a7bf13ed8c/research/heraclitus-erdos935-folded-phase-universal-quantizer.md), phase t gives density (1+(λ−1)·1[y≥t])/Z(t), with Z(t)=λ−(λ−1)t. Put L=log λ, x=log Z(y), θ=log Z(t). Since |dy/dx|=exp(x)/(λ−1), the new density is k(x−θ) on the circle of length L, where k(v)=exp(v)/(λ−1) for 0≤v<L, periodically extended. The factor λ for y≥t exactly wraps the exponent around the circle. Thus any phase mixture μ gives output ρ=k*μ.

**Exact inverse, but not in TV.** The derivative of k as a distribution is k−δ₀, so μ=ρ−∂ρ. Harmonic n is attenuated in magnitude by (1+(2πn/L)^2)^(-1/2). To see the instability, take phase densities (1±ε cos(2πnx/L))/L for fixed ε in (0,1). Their TV distance is 2ε/π, while that of the outputs is 2ε/π times this attenuation, tending to zero.

**Sharp stable inverse in a weaker metric.** For the geodesic distance on the circle,
```
W1(μ,ν) ≤ (2+L/2) TV(k*μ,k*ν).
```
For a 1-Lipschitz periodic test f, integration by parts turns its latent test into the output test f+f'. The oscillations of f and f' are bounded by L/2 and 2, respectively. This proves the inequality by Wasserstein duality, first for smooth tests then by approximation. Sharpness follows by taking the periodic triangular test which increases with slope 1 to L/2 and decreases with slope −1 to L. The values of f+f' just left of L/2 and just left of L differ by nearly 2+L/2. Take two disjoint smooth probability bumps g_+,g_- near those locations. The signed smooth density (1−∂)(g_+−g_-) has integral zero and is bounded, so a small multiple can perturb the uniform phase law while preserving positivity. The output difference is that multiple of the two disjoint bumps, and testing against f makes the ratio approach the stated constant.

**No label, arbitrary decoder.** The minimax TV decoder without receiving data is uniform on the transformed circle. Indeed average any proposed decoder over rotations and use convexity of TV. With A=(λ−1)/L, k crosses uniform at log A, so its worst-case error is log(A)/L−(A−1)/(λ−1), or 0.059959 for the binary Fibonacci model. Uniform on the circle is nonuniform in the old threshold coordinate: the earlier one-bin uniform-in-y decoder had error 0.119726. The arbitrary-decoder problem for more than one label is not addressed here.

These statements concern the folded geometric model and not the pointwise powerful-part inequality in Erdős #935.
