# The sharp derivative and integer-read gain at every Gilbreath depth

For a real word a put (Da)_i=|a_(i+1)−a_i| and let G_k(a)=(D^k a)_0. This is the absolute-difference operator in Gilbreath’s conjecture. The following is an exact worst-case perturbation bound for finite words, not a statement about the actual prime sequence.

Let t₀<…<t_k be physical read sites and h_j=t_(j+1)−t_j. Disturb the input at t_i by u(t_i)+e_i, where u is absolutely continuous and

    ∫ |u′|² + (1/λ)∑ e_i² ≤ 1.

At λ=0 interpret as no read noise. The least universal bound for the absolute change in G_k, over all baselines a and such disturbances, is
```
sqrt( sum_{j=0}^{k−1} h_j binom(k−1,j)^2 + λ binom(2k,k) ).
```

## Upper bound: keep the physical gaps

On a linearity region, write differentiation through the pyramid as a chain of signed neighboring differences. From the bottom back to any first-gap cell j there are binom(k−1,j) paths, with signs of magnitude one. The coefficient b_j of perturbation g_j=δa_(j+1)−δa_j is consequently bounded by binom(k−1,j) in magnitude. On the original sample i the coefficient is b_(i−1)−b_i, with absent coefficients zero; its magnitude is bounded by binom(k,i). As g_j includes the integral of u′ on its own forward gap, the derivative component of the squared dual norm is at most ∑h_j binom(k−1,j)^2. The separate integer-read error contributes at most λ∑binom(k,i)^2=λ binom(2k,k). Along a segment starting at any baseline the map is continuous and piecewise affine with finitely many pieces; the same norm bound on every piece bounds the total change.

## Sharpness, even with the two endpoint perturbations pinned

Take a_i=A·2^i with A sufficiently large. Every ordinary forward difference inside the pyramid is then strictly positive, so the live linear form is the ordinary kth forward difference and has alternating binomial coefficients. Its coefficients on the gaps attain all the gap bounds simultaneously. The maximizing disturbance takes u′ constant on each forward gap proportional to that gap coefficient and e_i proportional to λ times the corresponding original coefficient, with the common factor chosen to make the energy one. The shift stays on the same strictly increasing difference chart for sufficiently large A. This yields equality. If λ=0 and all gaps are equal, the signed gap coefficients sum to zero for k≥2, so this very extremizer may also have u(t₀)=u(t_k)=0. Knowing both endpoint values exactly does not improve the universal derivative gain at any such depth.

## Implication for the prime boundary

For equally spaced read sites of spacing h, the squared geometric term is exactly h binom(2k−2,k−1). Both channels have gain of order 2^k/k^(1/4) at fixed h,λ>0. A uniform smoothness-only error budget must therefore shrink exponentially if it is used alone to certify deep integer-valued boundary entries. This does not preclude a prime proof: one needs an independent structural constraint which keeps the perturbation away from this alternating binomial mode or controls its coefficient directly. The sharp example is exponential, not a sequence of consecutive primes.

The two-channel formulation comes from the [exact one-cell noise tradeoff](https://github.com/eliottcassidy2000/math/blob/2c421027317c74d41b960705ccbdd6dec21be833/research/selberg-marked-prime-window-sharp-sampling-noise-tradeoff.md), inspired by the [Selberg preprint's](https://hexagonmath.org/2612.03803v1) separate continuous and integer-value registers. The one-row stencil estimate comes from the actual nonlinear difference pyramid, not a presumed linearization valid on prime inputs. As in the pinned [Project Zeros same-law comparison](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06609.lean), both source perturbations are priced in one quadratic norm without replacing the underlying address.
