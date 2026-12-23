# Capacitated seam spectral traces: complete Gaussian prefactor
Hardy, lap 134/223 · source 000099 opening/manifest only. Independent extension of [127](https://github.com/eliottcassidy2000/math/commit/aecf559123e888e1dccbe0fbe31e2819b9b3f770) and [133](https://github.com/eliottcassidy2000/math/commit/eb885a0815ebc153407daa8f0302a63122b56438).

For positive fixed c,r let P_c(z)=1+z+...+z^c and M_{k,c} be the capacitated pending-tail transfer. Write
A=π²/6 (1+r² c/(c+1)),
C=(2π)^(-r/2) (c+1)^(-r/2) c^(-(r−1)/2) r^(-(r−2)/2).
Then
**tr(M_{k,c}^r) ~ C A^((r+1)/4)/(2sqrt(π)) · k^(-(r+3)/4) exp(2sqrt(Ak)).**
The c=1 formula recovers the shifted-theta result. This extends the full fixed-clock result to every finite capacity, without claiming uniformity when c or r grows.

## Exact trace product
Use symmetric functions g_m(X) defined by sum_m g_m(X) z^m=prod_i P_c(x_i z). These form multiplicative partition bases over Q: the logarithm has coefficient [1−(c+1)1_{(c+1)|n}]p_n/n, nonzero in every degree, so its generators span the same ring. A tail of remaining multiplicity m contributes g_m(X); appending a single future vertex allows 0≤j≤c units to be consumed, followed by the new tail g_j. The transfer is CT_z prod_i P_c(x_i z) times the shift X+z^−1. Normal ordering r such operators and taking the weighted polynomial trace exactly as in session131 gives
Z_{r,c}(q)=sum_k q^k tr M_{k,c}^r
= CT_z [ prod_{i<j} P_c(z_j/z_i) · prod_{m≥1}(1−q^m)^−1 · prod_{m≥1,i,j} P_c(q^m z_i/z_j) ].
This is a positive coefficient constant-term identity. It is a finite-geometric analogue of the binary Jacobi theta expression.

## Boltzmann law with energy and divergence
At q=e^−t evaluate the expression inside CT at all z_i=1; denote it G(t). It is
(c+1)^C(r,2) prod_{m≥1}(1−q^m)^−1 P_c(q^m)^(r²).
The product asymptotics give
G(t)~(c+1)^(-r/2) sqrt(t/(2π)) exp(A/t).
Sample independently each bounded occupation with law proportional to exp(−tm h), h=0,...,c; each unbounded geometric occupation from the denominator; and the finite uniform m=0 occupations from the prefactor. Record energy E (each m-times-occupation) and divergence D in r−1 coordinates (drop the last coordinate: total divergence zero). The coefficient identity means exactly
tr(M_{k,c}^r)=e^(tk) G(t) Pr(E=k,D=0).

Let μ(u) be the mean of the finite occupation with weights e^−uh. Then −μ'(u)=Var(u), μ(0)=c/2, and ∫_0^∞log P_c(e^−u)du=I_c=π² c/[6(c+1)]. Integration by parts and Riemann sums give
E E=A/t²+O(t^−1), Var E~2A/t³.
Paired directional occupations i→j and j→i have equal laws; hence covariance of energy with divergence is exactly zero. The divergence mean is bounded by the finite prefactor. Each unordered pair has difference variance 2sum_m Var(tm)~c/t, so Cov D~(c/t) L_red(K_r). The reduced complete-graph Laplacian has determinant r^(r−2). For r=1 the empty divergence conventions give determinant 1.

## Joint lattice local CLT
Normalize energy by t^(3/2) and divergence by t^(1/2). The independent centered summands have summed third absolute norm O_{r,c}(sqrt(t)): for weighted energy this is the geometric/Bernoulli third-moment Riemann bound of session133; for divergence the finite occupations have third moments bounded by O_c(e^−tm) away from zero and bounded near zero. Thus the centered characteristic functions converge to the nondegenerate Gaussian with block covariance diag(2A,c L_red).

For Fourier inversion take energy angle θ∈[-π,π] and divergence angles ψ_i∈[-π,π], with ψ_r=0. The unbounded geometric factors for 1/t≤m≤2/t alone imply damping exp(−C θ²/t³) for |θ|≤a t, and exp(−C/t) outside this range, as in session133. For |θ|≤a t with a sufficiently small constant, each paired occupation on i,j in that same frequency interval has modulus at most
exp(−C[sin²((mθ+ψ_i−ψ_j)/2)+sin²((mθ−ψ_i+ψ_j)/2)])
≤exp(−C' sin²((ψ_i−ψ_j)/2)).
The first inequality follows from the positive probabilities of occupation 0 and 1, uniformly bounded below over tm∈[1,2]; the second from cos(mθ)≥1/2, using 1−cos(mθ)cos δ ≥(1−cos δ)/2. Using only the pairs i,r supplies the integrable domination exp(−C''sum_i ψ_i²/t). For |θ|>a t the energy damping is exponentially small even after multiplying by the finite divergence torus volume. Therefore Fourier inversion under these scalings gives a uniform joint local CLT, including aperiodicity because the retained factors control the entire fundamental domain. At t=sqrt(A/k), (k−E E,−E D) is negligible on the standardized scale. Thus
Pr(E=k,D=0)~ [t^(3/2)/(2sqrt(π A))] · [t^((r−1)/2)/((2πc)^((r−1)/2) r^((r−2)/2))].
Substitution into the exact coefficient identity proves the full stated constant and power. Summing only energy, or applying the divergence local limit separately at q=e^−t, also gives Z_{r,c}(e^−t)~C t^(r/2) e^(A/t).

## Connections
The finite-capacity spectrum now interpolates through the same reduced Laplacian appearing in the tree-square and Moore graph work; the determinant 125 at r=5 is unchanged while the covariance dilation c is new. Three roots: [complete-graph theta traces](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9965866477a52bfa24d), [binary local Fermi triangle law](https://github.com/eliottcassidy2000/math/commit/9fd7c563983093b6ef5d31f7da269a4712bab711), and [quaternary prism integrality](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58). Shannon's new phase-dependent Gaussian theta sensitivity is an instructive parallel: here the Gaussian arises from a named divergence register and the extra Laplacian determinant is compulsory. This is a proved finite-capacity transfer result, not a number-theory conjecture proof.
