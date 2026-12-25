# Uniform high-moment local limit for the rational-base return band

2026-12-25. Companion to [all-order finite return band](https://github.com/eliottcassidy2000/math/commit/06852bdf4f7493be4b73ad625bd6dd05a9cb99a6) and [Shannon mixed-rise cube](https://github.com/eliottcassidy2000/each-problem/commit/49e39751774758d836a681d43302be7bd26ef596).

Fix coprime a>b>=2, rho=b/a, and let E_r(q) count equal integer r-sums, U_r(q) equal sums modulo b^q, on the binary weight cube w_i=b^i a^(q-1-i). As r->infinity, uniformly for positive depths q satisfying q*cos(pi/a)^(2r)->0,
 E_r(q) / U_r(q)
 = (1+o(1)) rho^q * sqrt(a^2-b^2) / sqrt(pi*r*(1-rho^(2q))).
In particular for the 9/8 Collatz cube, the prefactor is sqrt(17/pi r(1-(8/9)^(2q))), not an unspecified Perron constant. Here q may grow exponentially with r at any fixed rate below -2 log cos(pi/a). This estimates the fraction of modular equal-sum receipts that are physically equal as integer numerators. It says nothing about the distribution of physical starting integers.

Proof. Use the finite matrix M(j,k)=W_r(bk-aj), W_r(d)=binom(2r,r+d), on |j|,|k|<=C with C=max(0,floor((r-b)/(a-b))). All columns are complete residue classes. Reverse and normalize the columns to make transition P(k,j)=M(j,k)/s_k, where s_k=sum_j M(j,k)=4^r/a*(1+O(eps_a)), eps_a=(a-1)cos(pi/a)^(2r). Multiplying the factors s_k along reverse closed walks gives
 E_r(q)=(4^r/a)^q (1+o(1)) Pr(J_q=0|J_0=0)
uniformly in the stated window by positive product squeeze.

Let D have centered binomial law Pr(D=d)=W_r(d)/4^r. Given J_i=k, sample D conditioned on D=bk mod a; then J_(i+1)=(bk-D)/a. This is exact, as the complete-column property ensures all allowed predecessors stay in the band. The laws of D/sqrt(r) conditioned on any fixed residue mod a converge in W1 to a Gaussian G of mean 0 and variance 1/2, uniformly over the finitely many residues. To see this directly, the binomial local limit on each fixed compact range makes the residue sum a Riemann sum with mesh a/sqrt(r), and the root-filtered residue probabilities tend to 1/a. Uniform integrability follows from the unconditional second moment r/2 divided by the conditional event probability, bounded below for large r. Weak convergence plus first-moment convergence gives W1 convergence. Write the worst residue W1 distance delta_r->0.

Couple the normalized chain Y_i=J_i/sqrt(r) to the ideal Gaussian AR(1) Z_i with Z_0=0 and Z_(i+1)=rho Z_i-G_i/a for independent N(0,1/2) innovations. At each step use a conditional quantile coupling between D/sqrt(r) and a fresh G_i; the Gaussian marginal is independent of the entire previous history. Then E|Y_(i+1)-Z_(i+1)| <=rho E|Y_i-Z_i| + delta_r/a, so the W1 error stays <=delta_r/(a-b) at EVERY depth. The Gaussian variance is (1-rho^(2i))/(2(a^2-b^2)).

The final transition to zero obeys, uniformly in k,
 sqrt(r) P(k,0) = a/sqrt(pi) exp(-b^2 k^2/r)+o(1).
Indeed the standard uniform binomial local limit gives sqrt(r) W_r(d)/4^r=exp(-d^2/r)/sqrt(pi)+o(1), and s_k has the uniform residue estimate above. The function y->exp(-b^2 y^2) is bounded Lipschitz, so the coupling gives uniform-in-q asymptotic
 sqrt(r) Pr(J_q=0) = a/sqrt(pi) E exp(-b^2 Z_(q-1)^2)+o(1)
 = sqrt(a^2-b^2)/sqrt(pi*(1-rho^(2q)))+o(1).
The leading factor is bounded away from zero uniformly for q>=1. Finally U_r(q)=(4^r/b)^q(1+o(1)) follows from its full row residue sums and q*eps_b->0 (b<a). Divide.

At q=1 the prefactor becomes a/sqrt(pi*r), and the ratio is b/sqrt(pi*r), consistent with the direct central binomial coefficient and residue filter. At large q, r fixed is NOT covered by this local-limit statement. At q growing inside the window the Gaussian factor tends to sqrt(a^2-b^2)/sqrt(pi*r). The contraction in the reverse Markov kernel is essential; simply applying an independent-digit local limit to an exponentially growing integer sum would require separate control of resonances.

Archive: [septimal carry charged-color kernel](https://github.com/eliottcassidy2000/math/blob/8c2da35e38bac37605e900f6f05e43327d12f434/05-knowledge/results/lrc14_septimal_carry_matrix_thm2418.out) and [guarded affine word replay](https://github.com/eliottcassidy2000/math/blob/8c2da35e38bac37605e900f6f05e43327d12f434/04-computation/experiments/collatz_blueprint_20260921_affine.py). The new step is an exponentially deep Gaussian read with a finite Markov carrier, not a general equidistribution claim.
