# The negative atom-share correction survives steep weighting

For the [switch-atom finite-size sign question](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md), the steep regime admits a uniform expansion. Put n=k+1/2, p=λn and let t_n be the fraction of the current switch atom that cancels the tail. For λ/log n→∞,
```
t_n − [1/λ − 1/(exp(λ)−1)]
  ∼ −(1+3η)/(2nλ),
```
where η=sΔ'''(s)/(3Δ''(s)). In the Gaussian model η≈1.42260, so the correction is strictly negative. This does not settle λ→0 or the growing intermediate interval below logarithmic size.

In cell units, put d=D_*/s=n+C/n+O(n^−3), w(x)=(1+x/d)^−p. Divide both the smooth density and the later atom masses by the size of the switch jump. By Weil's right-branch expansion, the normalized immediate right density ρ satisfies ρ(0)=1−(1+3η)/(2n)+O(n^−2) and ρ(x)=ρ(0)+O(x/n) for 0≤x≤1/2. The smooth contribution from this interval can therefore be replaced by ρ(0) times the full integral ∫₀^∞w=d/(p−1), with error O(1/(nλ²)+exp(−cλ)). The moment for the O(x/n) term is d²/((p−1)(p−2)). The remote smooth contribution and the later atom bank are O(exp(−cλ)): their densities and atom amplitudes are uniformly bounded, spacing is uniformly bounded below, and beyond a fixed positive distance their weighted masses are bounded by the decreasing weight plus its integral from that distance. This works even for arbitrarily large λ, using the exact power weight.

Since d/(p−1)=λ^−1[1+O(n^−2+(nλ)^−1)], subtracting the atomic bank gives
```
t_n = 1/λ − (1+3η)/(2nλ)
       + O(1/(n²λ)+1/(nλ²)+exp(−cλ)).
```
The subtracted exponential in the displayed comparison is absorbed. This uses [the steep-weight localization](https://github.com/eliottcassidy2000/math/blob/6e049b9426d38841fa94df92ecbdc9033eaaacc3/research/gilbreath-supercell-weight-switch-layer.md) but retains the right-hand density after normalizing by the *actual* current atom. It matches the large-λ asymptotic of Weil's finite-size coefficient. Gaussian model only.

**Follow-up.** [Riemann's uniform estimate](https://github.com/eliottcassidy2000/math/blob/c3268b0749d13a98b85f2f48b91e3d2ab09957a1/research/riemann-gilbreath-switch-fraction-steep-sign-uniform.md) removes the logarithmic lower bound by subtracting the limiting geometric atom train before estimating the error.
