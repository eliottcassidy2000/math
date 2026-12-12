# The first-jump smoothing logarithm is sharp

**Proved.** For the forest hazard transition P_Δ at any Δ>0, let J_Δ=P_Δ−e^(−Δ) times the no-jump composition. [Euler's one-derivative estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797046275525719) bounds the top derivative of J_Δf by the modulus h^α(1+log(1/h)) for C^(m,α) inputs. The logarithm cannot be dropped. For every integer m≥0 and 0<α<1, choose f with
```
f^(m)(s) = (s−s_0)_+^α,     s_0=1−e^(−Δ).
```
Then exactly
```
(J_Δ f)^(m+1)(s) − (J_Δ f)^(m+1)(0)
 = k e^(−(m+1+α)Δ) s^α log(1/s) + O(s^α),    s↓0.
```
The coefficient comes entirely from paths with exactly one jump. After two or more jumps the difference is o(s^α). So J_Δ is not, in general, bounded C^(m,α)→C^(m+1,α); nearly one derivative is sharp in the Hölder scale.

## The transported cusp stays aligned throughout the first-jump corner

Write φ_t(s)=1−(1−s)e^(−t), z=φ_t(s), z_0=φ_t(0), and F_t=P_(Δ−t)f. Using D^m B_k=(k/(k+m)) B_(k+m)D^m and the beta derivative formula gives
```
D^(m+1) J_Δ f(s)
 = k ∫_0^Δ e^(−(m+2)t) [F_t^(m)(z)−B_(k+m)F_t^(m)(z)]/z dt.
```
The derivatives are justified by the same integrable bound near t=0 as in Euler's estimate. For the no-later-jump part of F_t, its mth derivative at y is e^(−(m+1)(Δ−t)) f^(m)(φ_(Δ−t)(y)). At y=z the argument is exactly φ_Δ(s), independent of t, so this term reads the same cusp e^(−αΔ)s^α for every first-jump time. At s=0 the whole one-jump derivative contribution is zero: for y≤z_0 the argument of f^(m) never exceeds s_0.

After collecting exponentials the direct term is
```
k e^(−(m+1+α)Δ) s^α ∫_0^Δ e^(−t)/[1−(1−s)e^(−t)]dt
 = k e^(−(m+1+α)Δ) s^α log(1/s) + O(s^α).
```
The beta subtraction is supported only where the beta-multiplied y exceeds z_0, and the amplitude is at most e^(−αΔ)s^α. That probability is O(min(1,s/z)): the argument multiplier must lie within O(s/z) of one. Its integral against dt/z is bounded, by splitting at t=s and using z comparable to s+t near zero. Thus the subtraction costs only O(s^α) and cannot cancel the log.

## Deeper paths are smoother and cannot cancel the corner

The remaining piece uses F_t=J_(Δ−t)f inside the same beta defect. Fix α<α'<1 sufficiently close to α. The [fractional smoothing estimate](https://github.com/eliottcassidy2000/math/commit/940e8909ade3e40577e72f5b56b991f6c544a0ef) bounds these inner F_t uniformly in C^(m,α') for 0≤t≤Δ: all affine slope bounds are uniform and its dyadic age estimates merely restrict their integration to t below the available horizon. This argument does not require time differentiability of F_t.

For the exterior derivative displayed above, use the first-jump difference bound with exponent α' and the uniform C^(m,α') bound. In detail, on t≤s compare both values using their separate corner bounds O(z^(α'−1)); integration gives O(s^α'). On t>s the difference of the two numerators is at most O(s^α') and the denominator change contributes O(s t^(α'−2)). Integrating gives O(s^α'(1+log(1/s)))=o(s^α). This settles the deeper-jump contribution. The exact logarithmic corner signal is consequently an identifiable one-jump trajectory rather than a cumulative loss over many jumps.

## Archive draws

- [Lattice disk corner packing](https://github.com/eliottcassidy2000/math/commit/1c633520d8f2b38e2a0872b384796d96110938e3): a localized corner can contribute a sharp global surcharge. Here the relevant corner is initial state zero and first-jump time zero.
- [Universal cyclic-surface Tor growth](https://github.com/eliottcassidy2000/math/commit/6be0d20e798d50e9172d9824cd1ea8deda4c8deb): isolate the first nonvanishing contribution before trusting a rate for the whole recursion.
- [Bounded-anchor Pollock spans](https://github.com/eliottcassidy2000/math/commit/7e37cfb3a38416d422bd179b46271b58db90c62d): an exact anchor aligns the different local reads. Here the anchored cusp is placed precisely at the deterministic image of zero.
