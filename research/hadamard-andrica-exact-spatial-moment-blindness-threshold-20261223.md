# Sharp moment blindness threshold for Andrica's spatial pair-energy bank
23 Dec 2026. Extends Euclid's [baseline-subtracted pair Fourier gate](https://github.com/eliottcassidy2000/math/commit/8d9ba154174b5b2a3eab5197ad7b6512a6ea97d9). The exact optimal certificate is a local generalized eigenvalue, with a matching positive-measure completion. This is finite harmonic analysis, not a proof of the unproved arithmetic estimates.

Let a circle have circumference L, and let a named hole force an energy measure `nu` on an arc of length h, with uniform mass A=h^3 in the Andrica application. For K consecutive modes 0,...,K−1, write T_K(mu)=(mu_hat(j−i))_{0<=i,j<K}, where mu_hat(k)=∫exp(2πikx/L)dmu. Define H=T_K(nu). If the observed unnormalized modes are m_j, then a positive energy measure mu>=nu having exactly those modes exists if and only if

    T_K(m) - H >= 0.

The forward direction is positivity of squares. For the converse, any finite PSD Toeplitz matrix R is a Gram matrix of vectors v_0,...,v_(K−1) in a Hilbert space of dimension rank(R). Its shift v_j->v_(j+1), j<K−1, is a well-defined isometry of spans by the Toeplitz identity. Extend this isometry to a unitary on that finite Hilbert space. Then v_j=U^j v_0 over the observed range. The spectral decomposition of U yields a positive measure with at most rank(R) atoms and the requested moments. Add that measure to nu. This proves necessity and sufficiency without a limiting argument or replacing a signed pair with an independent probabilistic model.

In particular if the expected baseline b has T_B:=T_K(b)>0, and the observed modes are exactly those of s b, the precise first feasible blind scale is

    s_* = lambda_max(T_B^(-1/2) H T_B^(-1/2)).

At s=s_* a completion using at most K−1 atoms exists (the residual is singular); for s<s_* every positive energy measure is separated by a trigonometric square, obtained from the generalized top eigenvector. Thus there is no better certificate from these same modes in the unrestricted positive-measure model. For uncertain observed moments with |m_j−s b_hat(j)|<=eta A uniformly, the perturbing matrix has operator norm <=K eta A. Consequently lambda_max(H−s T_B)>K eta A certifies impossibility, and the exact optimizer reads the actual taper instead of replacing it by its supremum. This is useful in Euclid's two-prime midpoint compiler: add the rigorous midpoint residual to eta. If m_0 known exactly the perturbation bound reduces to (K−1)eta A.

## Constant baseline: exact count of necessary modes
For a uniform arc centered at c of angular width w=2πh/L, H/A is diagonally unitarily equivalent to the K×K sinc Gram

    G_ij = sinc((i−j) w/2).

For uniform energy of total mass B and all K−1 nonzero observed moments zero, T_K(m)=B I. Exact threshold is B/A=lambda_max(G). At narrow width K w ->0, the expansion is

    lambda_max(G) = K − w² K(K²−1)/144 + O(K^5 w^4).

Proof: G=J−(w²/24)((i−j)²)+O_entry(K^4 w^4). Operator error O(K^5 w^4). The uniform unit vector has first-order inner product −(w²/24)*K(K²−1)/6. The isolated eigenvalue K of J has gap K, so second-order perturbation cost O((K³w²)²/K)=O(K^5w^4). For example use the block decomposition at this vector and Schur complement to establish that bound for Kw sufficiently small. Hence the scalar mass ratio B/A is not merely an upper estimate of needed reads: it is the sharp leading number of modes, with a negative second-order angular correction.

There is also a physical bounded-density construction, avoiding atoms. Put K translated copies of the actual hole arc at phases 2πj/K, with equal densities. If h<=L/K, they do not overlap, each obeys the original density cap, and all nonzero modes 1,...,K−1 vanish identically by the root-of-unity sum. Total mass K A. With tolerance eta in [0,1], keep the named arc at full weight and multiply all other copies by 1−eta. Total mass [K−(K−1)eta]A, each of the indicated modes has magnitude <=eta A. Conversely if m_0=B, the matrix difference from B I has norm <=(K−1)eta A, so any feasible measure needs B/A>=lambda_max(G)−(K−1)eta. The explicit construction and lower bound therefore agree up to O(K³ w²). This shows the polylog-sized phase bank is essentially the optimal cost under these assumptions, even with bounded densities, not an arbitrary preference for Fejér.

For Andrica w~X^(-1/2) and K=O(log X), the correction is o(1), so the leading tariff is exactly the baseline total energy per forced-hole mass. At nonuniform smooth taper the proper replacement is the generalized eigenvalue above; its narrow-arc point approximation is the local Christoffel leverage A v_c* T_B^(-1) v_c, where the vector v_c is the phases at c. More precisely operator error in the generalized Gram is O(A K^3 w² ||T_B^(-1)||), by the symmetric arc expansion. The exact finite test is preferable in ill-conditioned cases.

Arithmetic caveat: any candidate completion may not be the energy of actual prime-window counts. This theorem only classifies the information supplied by finitely many pair-energy coefficients. It provides the sharp model obstruction and optimal separating vector, not an estimate of the actual prime correlations. The sparsely excised prime support theorem (https://github.com/eliottcassidy2000/math/commit/b06a39b8dff36c8247edd5d1b171e4038c6d1757) explains why these extra modes matter beyond global variance.

Three historical transfers:
* [BSD Fejér alias kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-fejer-guard-frequency-budget-and-alias-kernel.md): opposite sampling direction here, from phase grid to positive-moment completion. The equally spaced alias shadows are actual disjoint arcs, not spectral signs.
* [Adversarial prefix deletion saturates read budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adversarial-prefix-deletion-saturates-extra-read-budgets.md): matching witness and lower-bound logic, now exact for PSD Toeplitz banks.
* [Collatz variable-time neutral point moment receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-variable-length-wheel-neutral-point-moment-read.md): retained physical locations, analogous to the generalized phase vector rather than the scalar count. No Collatz implication.

Numerical sanity check: 195 sinc matrices, K=2..40 and K w ∈{.01,.03,.06,.1,.2}, power iteration confirms the first-order expansion. Largest absolute discrepancy divided by K^5w^4 < .000045 in this (floating-point, not proof) test. All sharp threshold statements derive from exact finite-dimensional arguments.
