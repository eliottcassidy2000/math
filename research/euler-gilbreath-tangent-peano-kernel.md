# The positive cell kernel behind the tangent curvature balance

Write G(U) for the optimal gain, M its tangent slope and s the tangent lane deficit. On each tangent cell [sk,s(k+1)] in the growing-capacity Gaussian model, put H(U)=MU−G(U). This is nonnegative by the tangent envelope, with H=H'=0 at both endpoints. If μ is signed curvature (atoms minus smooth declines), then μ=−H'' distributionally. Consequently for every twice continuously differentiable weight f on the cell,

    ∫ f dμ = −∫ f''(U) H(U) dU.

This provides the exact positive kernel for [the mass and barycenter identity](https://github.com/eliottcassidy2000/math/blob/191795133128382289b0b90ea9b2e4d3b305d68f/research/gilbreath-tangent-cell-exact-barycenter.md). It gives strict sign against strictly convex weights and specifies how the deficit is spatially distributed rather than only which ledger wins.

Let u=U/s−k∈[0,1], A=−sΔ''(s), and d(u)=min(u,1−u). The [uniform rounding expansion](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md) gives

    H(s(k+u)) = (A s/(2k)) d(u)^2 + O(k⁻²)

uniformly over the whole cell. In the small shifted switching strip, changing the nearest count changes the squared distance by only O(1/k), so it does not change this formula. Hence the normalized kernel within a tangent cell converges with uniform density error O(1/k) to 12 d(u)^2 du. This is a symmetric two-sided quadratic law; its centered second moment is 1/40 (integrate 24 u²(1/2−u)² over u∈[0,1/2]). Its unnormalized mass is A s²/(24k)+O(k⁻²).

In particular the cell error for the shifted test f(U)=(U−sk)^r at fixed integer r≥2 is asymptotic to

    −(A s^r/(2k)) r(r−1) ∫_0^1 u^(r−2) d(u)^2 du.

The same positive kernel gives exact zero at degrees zero and one, without taking limits. All statements concern the Gaussian coefficient model, not prime data.
