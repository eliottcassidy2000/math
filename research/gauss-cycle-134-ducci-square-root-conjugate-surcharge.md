# Pass 149/223 — square-root mixed Ducci height surcharge

Manifest 000134, title only. Independent mathematical continuation of [joint multinacci Galois law](https://github.com/eliottcassidy2000/math/commit/a9249f25185d1a426acc72af68e349b6ba29d987).

Take distinct even degrees d_j>=4 with d_j>=j^2. Set k_j=d_j−1; choose a root beta uniformly from f_d(X)=X^d−...−1, let lambda_*=beta_*−1 for its Perron root, and X_d=log(lambda_*/|beta−1|). The previous theorem supplies independence between different degrees in the principal tensor chart. If m axes are used, one of each degree, log(B/M) = E[(X_d1+...+X_dm)_+]. We prove

log(B/M) ~ sqrt(pi/24) sqrt(m),

whereas the sum of the separate-axis surcharges is asymptotic to m Cl_2(pi/3)/pi (Cl_2(u)=sum sin(ku)/k²). Thus the nonseparable construction changes the logarithmic overhead from linear to square-root. This statement takes T→infinity at each fixed m first (the constants in Theta(B^T) are not asserted uniform in m).

## Root grid
The identity (2−beta) beta^d=1 follows from multiplying f_d by beta−1. The non-Perron roots lie strictly inside the unit disk (the multinacci Pisot property). Here is also a direct grid proof. For k=0,...,d−1 the map
F_k(z)=exp((−Log(2−z)+2pi i k)/d)
on the closed unit disk takes it into itself since |2−z|>=1, and is a contraction since |F'_k(z)|<=1/d there. Its unique fixed point has argument within pi/(6d) of 2pi k/d (the disk centered at 2 of radius 1 subtends pi/6); fixed points are distinct. F_0 has fixed point 1, the extraneous root. Remaining d−1 fixed points are the non-Perron roots, and one more positive root beta_*>3/2 exists by evaluating f_d at 3/2 and 2. Their radii satisfy 3^(−1/d)<=|beta|<=1. Thus each nontrivial location is uniformly O(1/d) from a circle-grid point, but distance from 1 is bounded below by c min(k,d−k)/d, using its angle and radius. Upper distance is <=2. The outside root gives X=0, and lambda_*→1 exponentially by 2−beta_*=beta_*^(−d).

## Distribution and moments
Uniform root choice converges to uniform circle angle, so
X_d => X=−log|1−exp(i Theta)|, Theta uniform on [0,2pi].
The preceding distance bound makes log powers uniformly integrable, even of any fixed order r: the contribution of the closest epsilon d points is bounded by a constant times (1/d) sum_{k<=epsilon d}(1+log(d/k))^r, which tends uniformly to zero as epsilon→0 (omit the finite d cases when passing to the limit). Hence moments up to order three converge, and the third absolute moments are uniformly bounded. Fourier series X=sum_{l>=1} cos(l Theta)/l in L² gives EX=0 and Var X=(1/2)sum l^−2=pi²/12. The exact finite-d mean is log(lambda_*)−log(d−1)/d by the norm of beta−1. Since d_j>=j² the sum of the absolute means stays bounded, by monotonicity of log x/x eventually and exponential proximity of lambda_* to 1.

## Mixed-height asymptotic
The variance sum is asymptotic to m pi²/12; the sum of centered third moments is O(m), so Lyapunov's condition proves normalized convergence to standard Gaussian. The uncentered drift divided by sqrt(m) vanishes. Bounded second moments give uniform integrability of the normalized positive parts. Standard Gaussian positive-part mean is 1/sqrt(2pi), yielding the coefficient sqrt(pi/24). The mean of X_+ is the integral from 0 to pi/3 of −log(2sin(theta/2))/pi, or Cl_2(pi/3)/pi, strictly positive. Moment convergence proves the separate-axis linear cost.

This distinguishes true multiscale cancellation from repeated copies: h identical axes have perfectly shared X and an exactly linear surcharge. Distinct root slots act as independent draws by an arithmetic theorem, not by imposing a random model on integer dynamics. This complements peer Rule30 mod4 phase gauge: the distinction between fresh and shared degrees is crucial to higher-order marginal errors.

Archive roots:
- [Newton power sums and forbidden values 7,21](https://github.com/eliottcassidy2000/math/commit/32b4c109a71562ba5247d0a556dc8429f7a4e54f), now an entire limiting root law.
- [Paley product-arcsine phases](https://github.com/eliottcassidy2000/math/commit/865d81d3d7a1f8f76c387bac46395ef8adb24cf6), related circle pushforward but different observable.
- [Pell nearby grids and correlation dimension](https://github.com/eliottcassidy2000/math/commit/9e6494759a1b26187788473cae4ccef2da8eac03), the log singularity here is integrable and grid-counted.

Next investigate distinct consecutive even degrees (the accumulated drift is logarithmic squared, still below sqrt(m)), and repeated multiplicity profiles. No conclusion for deterministic Rule30 or Gilbreath is asserted.
