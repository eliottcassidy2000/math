# Stable high-Walsh spectrum with fixed positive surplus: Dirichlet kernel split

Combine the [pseudoforest logarithmic sector](nemenyi-high-walsh-pseudoforest-logarithmic-components.md) and [cubic kernel expansion](nemenyi-coherent-graphs-fixed-surplus-cubic-kernels.md). Strip matching padding. Restrict to supports whose sum of positive component surpluses (e−v over components with e>v) is a fixed s≥0. Trees and unicyclic components remain unrestricted. Let F_{δ,s} count these stable high-Walsh support types at defect δ=2e−v.

Let K_r be the connected cubic kernel compensation constants and
\[
B_s=\frac{(6s-1)!!}{6^{2s}(2s)!},\quad B_0=1,
\qquad
\sum B_s t^s=\exp\left(\sum_{r\ge1}K_r t^r\right)
\]
as formal series. Write K_0^* for the pseudoforest amplitude K(1) in its degree−1/4 singularity. Then
\[
F_{\delta,s}\sim
\frac{K_0^*\,\rho^{2s}c^{-3s}B_s}{\Gamma(3s/2+1/4)}
\rho^{-\delta}\delta^{3s/2-3/4}.
\]
This is a fixed-s hierarchy, not a uniform statement with s growing.

## Proof and component partition law

Positive-surplus connected coherent components with surplus r have defect v+2r and OGF G_r(z)=z^{2r}g_r(z). Their leading singularity is
\[
G_r(z)\sim \rho^{2r} K_r c^{-3r}(1-z/\rho)^{-3r/2}.
\]
Mark total positive surplus by y in the boson/fermion component product. Its log contains Σ_{r≥1} y^r G_r(z) from first multiset terms. The higher repeated-type terms y^{kr} G_r((-1)^{k-1}z^k)/k, k≥2, are analytic near ρ and consume positive surplus kr; thus at any fixed s their contributions have strictly lower pole order than those made entirely of first terms. Expanding the first-term exponential to y^s gives common pole order3s/2 and coefficient ρ^{2s} c^(-3s) [y^s]exp(Σ K_r y^r)=ρ^{2s}c^(-3s) B_s. Multiply by the pseudoforest singularity of order1/4 and transfer.

More specifically, write m_r for the number of positive-surplus components of surplus r. For any fixed partition Σr m_r=s, its probability in the uniform stable class converges to
\[
\frac1{B_s}\prod_{r\ge1}\frac{K_r^{m_r}}{m_r!}.
\]
This is exactly the component-surplus law of the cubic configuration model formed by pairing 6s stubs at 2s labeled 3-stub vertices. The connected kernel weights appear because nonidentity kernel symmetries have lower pole order.

Given a surplus partition r_1,...,r_j, order equal-surplus components uniformly at random to make their positions exchangeable. The fractions of total defect carried by these j components and by the entire pseudoforest part converge jointly to
\[
\operatorname{Dirichlet}(3r_1/2,\ldots,3r_j/2,1/4).
\]
Indeed each ordered component coefficient after exponential tilting by ρ has asymptotic density factor n^{a-1}/Γ(a) with a=3r_i/2; the pseudoforest has a=1/4. On interior compact regions of the simplex the discrete joint counts are Riemann sums with these factors and continuous asymptotic weights. The resulting normalized Dirichlet density has total integral one (the beta integral equals the coefficient asymptotic denominator), so no boundary mass can remain. Odd nonrepetition constraints and repeated even component corrections are lower-order as in the OGF proof.

For s=1 there is one bicyclic component, with fraction Beta(3/2,1/4) of mean 6/7. For s=2, K_2=5/16, B_2=10395/31104; probability of one surplus-2 component is 72/77 and of two bicyclic components 5/77. In either case the pseudoforest fraction has Beta(1/4,3s/2), so its mean is 1/(6s+1). Thus a one-surplus increase changes the defect allocation by a genuine 3/2 Dirichlet parameter, independent of the parity of n.

Three archive roots: [Dirichlet partition cross-field dictionary](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562), [four-loop excess-three configuration kernels](https://github.com/eliottcassidy2000/math/commit/ce3e3b8277cb98f0440c32c87bbdd7bdc6c82af9), [full versus fixed-HP cut-cycle tiling](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df). The result is a hierarchical distribution for a fixed surplus sector of the tournament Walsh spectrum, not the full A000568 asymptotic.
