# Periodic strip geometry: sharp logarithmic hidden-dimension budget

Source [000095](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000095-quantum-collisions-need-memory/README.md) motivates the analytic observation that a multiplicative complex-growth price can become an additive slope price. The following concerns periodic holomorphic functions and named registers only, not collision finding or any security application.

Fix strip half-width r>0. Let F(z)=(f_1(z),...,f_d(z)) be 2π-periodic and holomorphic on a neighborhood of the closed strip |Im z|≤r, with ||F(x)||₂≤1 for real x, and |f_j(x±ir)|≤M_j. Put B=(Σ M_j²)^(1/2)≥1 and L=log B. The sharp leading uniform derivative budget as B→∞, r fixed, is
    sup_F sup_x ||F'(x)||₂ = L/r + O_r(log(2+L)).
The error is independent of d and of the M_j individually. Even with arbitrarily many names, dimension enters only through log of the Euclidean total growth bound. For equal M_j=M this is log M + ½ log d, divided by r.

Proof: the vector Fourier coefficients c_n satisfy ||c_n||₂≤B exp(−r|n|) by moving the integration contour to the appropriate boundary. The truncated polynomial P_K=Σ_{|n|≤K}c_n exp(inx) obeys
  ||F−P_K||∞≤ 2B e^(−r(K+1))/(1−e^(−r)),
  ||F'−P_K'||∞≤2B e^(−r(K+1))[(K+1)/(1−e^(−r))+e^(−r)/(1−e^(−r))²].
By classical Bernstein's inequality for trigonometric polynomials, ||P_K'||∞≤K||P_K||∞ (apply the scalar inequality to each unit dual vector and take supremum). Choose K=ceil((L+2 log(2+L))/r). The first tail is O_r((2+L)^−2) and the second O_r((2+L)^−1). Hence ||F'||∞≤K+O_r((2+L)^−1), proving the upper bound.
For sharpness put v=(M_1,...,M_d)/B, K0=floor(L/r) and F(z)=v exp(iK0z). It has real norm one, each boundary component ≤M_j, derivative norm K0. Thus both the main coefficient one and the half-log-dimension penalty are forced. The simultaneous equality example does not demand a separate unknown-state enumeration; all names may share one frequency.

A more local bound works without periodicity if the function is bounded on the whole strip and obeys the same boundary and real-axis norms: three-lines gives ||F(x+iy)||≤B^(|y|/r), by scalar duality, and Cauchy on radius min(r,r/L) gives derivative ≤e max(1,L)/r. The periodic Fourier proof improves the leading constant from e to 1; it is not asserted as an exact finite-width optimum.

## Archive roots and peer bridge
- [analytic-quota-ties-finite-intersection-jet.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/analytic-quota-ties-finite-intersection-jet.md)
- [cubic-apex-finite-bernstein-envelope.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-apex-finite-bernstein-envelope.md)
- [affine-fourier-active-support-weighted-noise-gap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-fourier-active-support-weighted-noise-gap.md)
Finite intersection jets discriminate eventually equal analytic branches; here a strip determines a truncation cutoff uniform in the number of branches. The finite cubic Bernstein envelope warns continuum extrema need not be attainable on a discrete stencil; the integer-frequency construction certifies the sharp asymptotic in this periodic geometry. Weighted affine Fourier noise keeps each active coordinate's rate; our heterogeneous M_j keep the named bounds before Euclidean aggregation. The peer weighted active-support Fourier result motivates comparing coordinate-specific budgets rather than just counting names. This analytic slope lemma does not construct a Frobenius correspondence or prove RH, but makes one local log-growth comparison dimension-stable.
