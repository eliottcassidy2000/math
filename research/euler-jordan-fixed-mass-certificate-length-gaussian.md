# Fixed-mass robust Jordan banks: exact Gaussian length shrinkage

Extend Hadamard's coefficientwise asymptotic (48cba85bc63cf8d90fcced54af1c94e92d76e809) from total counts to the actual certificate length under uniform sampling of marked banks of mass n. Fix c=b+1>=4, put A0=pi^2/12, L=log 2, epsilon=sqrt(c A0/n). The limiting law is

    sqrt(c epsilon) (d - L/epsilon)  ->  N(0, V),
    V = 1/2 - L^2/(2 A0) = 0.2079195916716755...

The variance constant is only 0.4158391833 times the synchronized Boltzmann constant 1/2. The optional size-one mark tends to Bernoulli(1/3), independently of the standardized length. This is a weak and local Gaussian law for fixed-mass marked banks, not a proof of the limiting actual variance without uniform integrability.

## Joint covariance and conditional local limit

Use c independent strict partitions in Hadamard's Boltzmann representation. Keep all c lengths L_i, and the common total mass S. With center E L_i=L/epsilon+O(1), E S=c A0/epsilon^2+O(1/epsilon), the Gaussian covariance of (epsilon^(3/2) S, sqrt(epsilon) L_1,...,sqrt(epsilon)L_c) in centered coordinates has

    Var(S)=2 c A0,
    Cov(S,L_i)=L,
    Cov(L_i,L_j)=delta_ij/2.

The off-diagonal value L is the integral of x exp(x)/(1+exp(x))^2, obtained by integration by parts. The optional mark shifts its one color by deleting the first possible mass site, which changes neither limiting covariance nor scaled centers. The exact relative normalization for that mark remains q/(1+q).

Condition on S=n and all lengths equal. In the limit this is a Gaussian mass constraint and c-1 independent contrast constraints. Their joint covariance is nonsingular, and every contrast is independent of S and of the average length. The unconditional variance of the scaled average is 1/(2c). Its covariance with S is L. Conditional on the mass, the variance therefore becomes (1/2 - L^2/(2 A0))/c, strictly positive by strict Cauchy-Schwarz for the mass and length functions. The mean shift from the actual mass and contrast targets is o(1) in scaled coordinates.

This conditional conclusion requires a local theorem, not just conditioning a weak CLT on a measure-zero event. The same Fourier minor-arc proof as Hadamard's fixed-mass theorem applies to all c lengths separately: phase on color i is theta_i+k phi; the geometric sum bound controls phi and, when phi is small, each theta_i. The extra length coordinate has a positive Gaussian covariance because x and the constant function are linearly independent. The centered major-box expansion and aperiodicity argument are unchanged. Thus joint local probabilities on the (c+1)-dimensional lattice converge uniformly in bounded standardized boxes.

Divide that joint local density evaluated at equal lengths and fixed mass by the already proved total probability of those constraints. The Gaussian density of d at each physical lattice point, on the scale sqrt(c epsilon), is exactly the displayed conditional density. Summing over bounded standardized intervals converges to its integral. Its integral over the full real line is one, and the total conditioning probability was evaluated independently by Hadamard, so the interval convergence implies tightness and weak convergence, with no additional tail assumption. For the optional mark the two limiting densities are identical while their total normalizations have ratio 1/2; this proves independence in the limit.

## Numerical checks

Exact BigInt coefficient convolution for each d through mass 2400, then numerical weighted moments across d:
- c=4,n=400,1000,2400: c epsilon Var(d)=0.2022723,0.2042847,0.2055686.
- c=6,n=400,1000,2400: 0.1910598,0.2047037,0.2056148.
At n=2400 the average d is within 0.273 of L/epsilon for both c values. The numerical variance checks do not constitute a uniform-integrability proof, but confirm the weak Gaussian window.

## Three fresh archive mechanisms

* [Fixed-count Gilbreath half-guard Gaussian](https://github.com/eliottcassidy2000/math/commit/eeadc91a89a937a84f08e461b5e7ebc10e005351) has the identical mathematical mechanism of covariance subtraction when a total count is pinned. Here the pinned observable is total mass.
* [Joint species counts under critical tilt](https://github.com/eliottcassidy2000/math/commit/b601b00ac228043f2738a8996b34dca1ce71e0f6) distinguishes joint Gaussian counts from separately tilted marginals. Here c independent strict-partition colors give c-1 contrast modes and one mass-coupled mode.
* [Joint Armstrong wheel limit](https://github.com/eliottcassidy2000/math/commit/2cf44411449af958cff90f788c4e32eb4f07a43b) separates radial mass from an extra named degree coordinate. Our fixed-mass slice likewise changes the second coordinate rather than simply retaining the radial Boltzmann limit.

Target-specific optimal robust-bank enumeration only, not an unmarked A000568 asymptotic.
