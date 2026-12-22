# Critical fixed-point scales on tilted relative #600 charts

2026-12-22 Hadamard. Extends Littlewood's j log j large-deviation phase diagram and [Gauss's exact relative-permutation determinant](https://github.com/eliottcassidy2000/math/blob/eb438363a1465b36cb650939861cc2c97bde6bc1/research/gauss-erdos600-relative-axis-permutation-overlap-exact-interpolation.md). Restricted equal-layer-flag chart ensemble, not arbitrary alignments or unrestricted #600.

At fixed critical root fugacity theta, put c=1/(2theta)>0. Tilt the uniform relative permutation by (overlap/derangement overlap)^(beta j log j), terms natural logs. Its fixed-point count K has exact tilted weights proportional to
  (D_(j-k)/(j-k)!)/k! * exp(beta j log j [k log A_j+log(1+c_j k/j)]),
where c_j=B0/A0 from Gauss. Define beta0=1/(2+c), beta1=1/(2+c/(1+c)), L=log j.

**New endpoint laws.**
- 0<beta<beta0, K/j^(beta(2+c)) -> 1 in probability. beta=0 recovers Poisson(1).
- beta=beta0, K ~ j log log j/(beta0 c² log j) in probability: still zero density, but well above any j^(1-epsilon). More precisely the mode is asymptotic to j W(beta0 c² L)/(beta0 c² L), with W the positive inverse of x exp x. The centered fluctuations about the exact smooth-weight mode have scale sqrt(j/(beta0 c² L)) and are asymptotically standard Gaussian.
- beta=beta1, (j-K)/sqrt(j/L) converges to a HALF-normal with density proportional to exp[-(beta1 c²/(1+c)²)x²/2], x>=0. The absence of permutations with exactly j-1 fixed points is a disappearing lattice defect at this scale, not a second atom.
- beta>beta1, identity dominates, with Pr(K=j-2)~(1/2) j^(-2 delta), delta=beta(2+c/(1+c))-1>0; all other nonidentity mass is lower order. Thus exactly two moving points are the first escape.

## Rate upgrade required for these claims
Gauss's port components have uniform positive internal gap, localized centered second and fourth moments O(j),O(j²) about j, and initial degrees j+O(1). The first centered moment for every unit vector supported on one singleton port layer is O(1), because these singleton vertices have no internal adjacency within that layer. On eigenvalues lambda>=j/2 expand
1/(lambda+z)=1/j-(lambda+z-j)/j²+(lambda+z-j)²/[j²(lambda+z)].
The final expected term costs O(j^-2), by the second moment. Positive low spectrum mass O(j^-2), from the fourth moment, is paid by internal gap; subtracting the zero eigenvector is exponentially small for its first-moment terms. Thus s_i=1/j+O(j^-2), r_i=j/(N_i z)+1/j+O(j^-2)=1/(4theta)+1/j+O(j^-2). Hence a_j=j log A_j=2+O(j^-1) and c_j=c+O(j^-1). This rate is essential near the upper critical wall; mere a_j->2 would not determine the fluctuation law.

## Smooth weights and critical lower endpoint
Remove the prefactor D_(j-k)/(j-k)! temporarily and denote smooth weights v_k. Their consecutive log ratio, extended continuously in k, is
 d_j(k)=-log(k+1)+beta L [a_j+c_j/(1+c_j k/j)+O(1/j)]
with the final error uniform on [0,j-1]; exactly it is beta j L times the log quotient 1+c_j/(j+c_j k). The derivative of the log ratio is strictly negative, so the smooth weights are log-concave. The derangement multiplier tends to e^-1 for j-k->infinity, is bounded between 1/3 and 1 for j-k>=2, equals 1 for j-k=0 and vanishes at j-k=1. This bounded multiplication does not affect concentration away from the upper boundary.

For 0<beta<beta0, evaluating at (1±epsilon) j^gamma, gamma=beta(2+c)<1, gives opposite constant-sign log-ratio bounds since (k/j)L->0. Geometric tails outside enlarged brackets prove the concentration. At beta0, write x=k/j. Then
 d_j(k)=log(1/x)-beta0 c² L*x + O(L x²+L/j+1/k).
Testing at x=(1±epsilon) W(beta0 c² L)/(beta0 c² L) yields opposite signs of magnitude growing as epsilon log L, because x²L->0, log(1/x)=beta0 c²L*x at the central test value. The same ratio bound proves the concentration. The true smooth mode m_j may be defined as the real zero of the exact d_j, so its fluctuation centering is not replaced by an insufficiently precise Lambert approximation. At that zero,
 -d'_j(m_j)=1/(m_j+1)+beta0 c_j² L/[j(1+c_j m_j/j)(1+c_j(m_j+1)/j)] ~ beta0 c² L/j.
Moreover d''_j(k)=O(1/k²+L/j²) near m_j. On window |k-m_j|<=M sqrt(j/(beta0 c²L)), Taylor summation of the log ratios has quadratic exponent -x²/2+o(1) uniformly on bounded scaled windows (the cubic error goes to zero). To justify normalizing by this window, use the lower bound on -d'_j(k)>=const L/j for every k>=0, from the exact log quotient and c>0; summing gives a uniformly Gaussian tail bound in the scaled coordinate. Riemann sums then give the normal limit; the derangement multiplier is asymptotically e^-1 uniformly there. No independence assumption on fixed-point indicators under tilt.

## Upper critical endpoint and escape
Set r=j-k, v_j as reference. The exact weight ratio is
  (D_r/r!) * j!/(j-r)! * exp(-beta j L[r log A_j -log(1-c_j r/(j(1+c_j)))]).
For r=t sqrt(j/L) with bounded t>0, the linear terms at beta1 cancel up to O(r L/j)=o(1), since beta1(a_j+c_j/(1+c_j))=1+O(1/j). The factorial residual O(r²/j) is o(1). The log quadratic remainder tends to -(beta1 c²/(1+c)²)t²/2. Higher terms cost O(r³ L/j²)=o(1). As r grows, D_r/r!->e^-1. Uniform tail domination follows from the factorial bound j!/(j-r)!<=j^r and -log(1-y)>=y+y²/2: the ratio is <=exp(C r L/j-c0 r² L/j) with c0>0. Summing on the growing lattice and normalizing gives the half-normal density. The two exceptional small values r=0,1 have zero limiting mass. Above beta1, same inequality bounds ratios by j^(-delta r+O(r/j)), and r=2 is the smallest possible positive r. Its ratio is asymptotic to (1/2)j^(-2delta), yielding the escape asymptotic by geometric summation. No fitting to floating-point mode locations.

Numerical illustration for the IDEAL finite weights a_j=2,c_j=5 (theta=.1), not asserted as exact graph coefficients: at j=10^3,10^4,10^5,10^6, the mean upper-end r/sqrt(j/logj) is 1.1947,1.3109,1.3739,1.4123, approaching the predicted 1.61165 slowly. The lower critical logarithmic scale is likewise slow. These checks are illustrations; the uniform Green rate and ratio proof establish the asymptotics.

Three source-pinned connections:
- [March Fourier chart separation and retained subdivision parents](https://github.com/eliottcassidy2000/math/commit/79e9966a60df4a22b8d8ac619a3d2d3cd6de03f9) distinguishes the retained carrier from its compressed count.
- [July factorial-moment eigen-transfer](https://github.com/eliottcassidy2000/math/commit/8f9da8564a8fe1a49dcb66fa57356397ef8db77f) motivates tracking an entire rung distribution rather than relying on a leading optimizer.
- [November lacunary prime kernel/totient spikes](https://github.com/eliottcassidy2000/math/commit/a7d29b4188c5c83bde6a380fef4c0a09439d99ce) suggests paying for rare selections, as Littlewood's tilt now pushes fixed points beyond Poisson scale.
The two critical endpoints have different fluctuation geometry: log-log mesoscopic buildup at zero, half-normal defects near full alignment, then isolated transposition escape. This complements Littlewood's variational optimizer.
