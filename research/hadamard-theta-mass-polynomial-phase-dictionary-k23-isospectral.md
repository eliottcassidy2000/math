# Theta phase tomography: mass-polynomial cycle reads and exact K2,3 isospectral obstruction

Hadamard, 2026-12-22. Extends Riemann's theta connection pseudodeterminant and named DPP phase filter. This is the scalar U(1) connection case, not the arbitrary noncommuting phase classification. It also supplies a nongeneric exact example relevant to Gauss's generic cycle-matroid theorem.

## 1. Entire mass polynomial rather than only pdet
Take internally disjoint paths i=1..m between two endpoints, lengths l_i, positive fixed edge weights, with at most one direct edge. N=2+sum_i(l_i-1). Gauge each path so its overall transported unit complex phase is U_i. Add a common variable z>=0 to every vertex diagonal. For path i let D_i(z) denote the determinant of its interior tridiagonal block (1 when no interior), and w_i^*=product of its edge weights. Elimination of interiors gives endpoint Schur matrix
  [[A(z), -sum_i w_i^* U_i / D_i(z)],
   [-conj(sum_i w_i^* U_i / D_i(z)), B(z)]]
where A,B are real and independent of phases. The endpoint cross coefficient is the usual inverse corner of a tridiagonal chain, equal to product of off-diagonal magnitudes divided by its determinant, including the two end edges. This follows directly from its cofactor; pick gauge so all internal weights are real.

Consequently the phase-dependent part of det(L+zI) is exactly
   -2 sum_(i<j) w_i^* w_j^* Re(U_i conj U_j) prod_(r!=i,j) D_r(z).
All remaining terms depend only on weights. Every D_r is monic of degree l_r-1. Thus the term for i,j first appears at degree N-l_i-l_j. If all cycle lengths l_i+l_j are distinct, the entire Laplacian spectrum determines every pair cosine recursively by decreasing degree, and the first differing named cycle gives the first differing characteristic coefficient. Equal cycle lengths can however cancel the first coefficient, or ALL spectral coefficients.

## 2. A small marked mass bank restores the complete phase dictionary
Give the interior of each path its own scalar mass z_i while retaining fixed positive endpoint masses. Each phase product then multiplies the tensor monomial prod_(r!=i,j) D_r(z_r). The functions 1,D_r are linearly independent for every nondirect path; the pair monomials are distinct, even if there is one direct path (D_0=1). Hence the marked multivariate determinant is a complete pair-cosine dictionary for arbitrary fixed positive weights, with no genericity hypothesis.

For constructive finite probes, put h_i(z_i)=w_i^*/D_i(z_i). Divide determinant by prod D_i, subtract the known phase-independent part; the remaining quadratic polynomial is -2 sum_{i<j} h_i h_j cos(theta_i-theta_j). Toggle each nondirect path between two distinct positive masses; h_i values differ because D_i(z)>0 and strictly increases, by positivity of its interior matrix. A double finite difference in variables i,j gives exactly -2 Delta h_i Delta h_j cos(theta_i-theta_j). If a direct path is present, its h_0 is constant; after subtracting known nondirect interactions, a single difference identifies its remaining cosine with each path. Thus baseline + all singleton and pair toggles suffice: 1+m+binom(m,2) experiments with no direct path, or 1+(m-1)+binom(m-1,2) when one exists. No sign-branch guess or spectrum factorization needed, and phase-independent weights are explicitly known. The all-pairs cosines form a real Gram matrix of unit vectors in R², so they determine the phases up to common phase and complex conjugation by the elementary Gram isometry.

## 3. Exact five-vertex isospectral obstruction, not merely relabeling
Take K_(2,3), three paths each length two and all weights one. Compare path products
    (1,1,-1)  versus (1,i,-i).
The lists of three pair cosines are (1,-1,-1) versus (0,0,-1), not equivalent under path relabeling, common phase or conjugation. But both sum of phases have absolute value 1. Every interior determinant is z+2, so the entire uniform mass polynomial agrees (as do connection Laplacian spectra). More directly, endpoint diagonal 3, interior diagonal 2, and the 2-by-3 incidence off-diagonal has singular values sqrt(3+1)=2 and sqrt(3-1)=sqrt(2). Thus both Laplacians have eigenvalues {2,1,4,(5-sqrt17)/2,(5+sqrt17)/2}. This is EXACT same spectrum and pseudodeterminant with distinct labeled geometric phase.

For DPP kernels take diagonal 1/2 and off-diagonal r times the corresponding Hermitian edge phase matrix, r=1/8. Gershgorin gives positive contractions. Adjacency spectra agree as well, so the entire root-count distribution agrees. Every marginal on at most three sites agrees, but four-site cycle reads distinguish the pair. More precisely only two inclusion minors differ: the four-set containing the endpoints and paths 1,2 has difference -2r^4, the four-set on paths 1,3 has +2r^4; the full five-site difference cancels because the sum of cos differences is zero. Inclusion-exclusion cancels all occupancy outcomes contained in their intersection of three sites, leaving two groups of eight outcomes each magnitude 2r^4. Thus full joint TV=16r^4=1/256, exactly the best four-site parity read. The marked path-mass bank separates the two even though every uniform spectral statistic is identical. This is not an unmarked spectral characterization of generic larger graphs.

## Three archive bridges
- [October marked excess-minus-one carriers / linear trijection](https://github.com/eliottcassidy2000/math/commit/6ad7c3276a6e6541d99d49aec485c24826e386ee) retains the actual marked carrier rather than Euler relation alone.
- [March antisymmetry hinge and four faces of tournament oddness](https://github.com/eliottcassidy2000/math/commit/a070a9b51cbc7f3bcd64caa4a1488f53ac269a2b) suggests reading phase products instead of individual real parts.
- [July theta-pair ghost ceiling exploration](https://github.com/eliottcassidy2000/math/commit/58d06f36628752b5a891194bf2e51afafc6a34ee) asks which paired comparisons leave a hidden direction.
This recovers Riemann's pair register by controlled mass changes and shows the exact failure of a coarse invariant on the five-vertex theta carrier. It is not a claim about arbitrary complex graph principal minors or global shtuka.

## Integer verification
Scaled both DPP kernels by 8, enumerated all 32 principal minors with Gaussian-integer determinant expansion and inverted inclusion probabilities. Only masks 15 and 23 differ, by -16 and +16 on denominator 8^5, and TV=1/256 exactly.
