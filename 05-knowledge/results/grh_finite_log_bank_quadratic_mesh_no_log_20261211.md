# Quadratic log interpolation gives an h^(2/3) mesh term without a logarithm

Combine [Euler's local-L1 refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797030316673379) with the [signed interpolation argument](grh_log_inverse_mesh_linear_interpolation_no_log_loss_20261211.md). For the same fixed-profile inverse, use a uniform log mesh of spacing h (or adjacent spacings uniformly comparable to h), including the observation-window endpoints. With sample error delta from the target constant, half-width D>=2, bounded monotone tail 0<=rho<=M as before, and inverse scale epsilon<=1, the center error is

    O(M epsilon + delta/epsilon + M h²/epsilon² + M exp(−2D)).

Thus the mesh-only term is O(M h^(2/3)), with no logarithm. No new smoothness of rho is assumed.

## Quadratic instead of linear interpolation

Between successive nodes interpolate using those nodes and one adjacent extra node, taking the stencil on the available side at the two boundaries. The three Lagrange coefficients have bounded absolute sum, and the error functional annihilates all quadratics, regardless of the side of the stencil. Let J be the primitive of K which decays at minus infinity. Distributionally a=K*rho has this interpolation error equal to the corresponding error of J integrated against d rho (the boundary term is zero, or vanishes directly on the signed interpolation functional). The one-sided density condition gives d rho=rho dt−d mu for mu nonnegative, hence |d rho|=O(M) on every interval of length one.

For a fixed source location y, at |x−y|<=4h the interpolation error of J(x−y) is O(h), since the singular part is a multiple of (x−y) log|x−y| and the affine term times log h cancels on rescaling. For 4h<|x−y|<=2 use the third derivative J'''=K''=O(|x−y|^(−2)) and the quadratic interpolation error bound: O(h³/|x−y|²). Farther away the same derivative decays exponentially. The integral over an x-unit interval, for nearby y, is O(h²) (near 4h contributes h², and h³ int_(4h)^2 u^(−2)du also contributes h²). For distant y it decays exponentially. Integrating against the bounded unit-interval variation gives O(M h²) local L1 error over every unit interval in the observed window. This uses positivity only to control variation, not to assume a continuous density.

The exact inverse-bump kernel has sup norm O(epsilon^−2) on the central unit interval, exponential tails away from it, and L1 norm O(epsilon^−1), as in the prior log-bank argument. Weight the interpolation error by the sup bound and summable exterior envelopes, but weight the sample error only by the L1 bound. The bounded interpolation stencil preserves the O(delta) error in sampled values. Outside the window keep the original O(M exp(−2D)) bound; no interpolation outside it is required. Apply the two one-sided bumps to trap rho(t0). This proves the displayed estimate. With both data and mesh errors one can choose epsilon on the scale max(sqrt(delta/M),h^(2/3)) when these are small.

The reason the log disappears here is that quadratic cancellation differentiates the primitive three times rather than twice in the far-field error. This is still a fixed-profile sampled inverse, not an optimizer interchange, a signed prime estimate, or GRH.
