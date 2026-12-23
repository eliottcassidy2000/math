# Cycle 081 — theta-function window of carousel Hamiltonian defects

Manifest 000081 title only; independent tournament mathematics. Roots: [integer Gaussian rounding extrema](https://github.com/eliottcassidy2000/math/commit/822038669747f1471374d919d776f51b9b7fa26e), [Poisson relation lattice density](https://github.com/eliottcassidy2000/math/commit/381a0cadb3616d67ebc24936d08aa64c88c0e92f), [Rogers-Ramanujan prime divisor families](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6). Completes the critical square-root window of 080.

Let j/sqrt(m)->sigma>0, fix x real, lambda_j=log((j+1)/j), a_j=log(1+1/(m+1-j)). Let N be nearest integer to [m lambda_j+log(m/j)+x]/a_j, and T_k the k-defect path-cover contribution to H of the transitive giant carousel. Then
      H/T_(j-1) -> Theta_sigma(x)
        = sum_(l in Z) exp[-l x - l(l-1)/(2 sigma²)].
More strongly the centered defect k-(j-1) under the probability proportional to its contribution converges in total variation, and with every fixed finite moment, to the discrete Gaussian weights in this sum. Thus the first two-coordinate window becomes a full theta register exactly when the defect index reaches sqrt(m).

Proof. For k within [j/2,2j], 080 gives the uniform asymptotic c_k/(m! m^k(k+1)^m/k!)=(1+o(1))exp(-5k²/(2m)); uniformity follows by compactness/subsequence from the theorem for any k/sqrt(m) tending to value in [sigma/2,2sigma]. Consecutive Gaussian prefactors have ratio1+o(1). Coupon errors are uniformly o(1), since N/(m+1)~sqrt(m)/sigma. Therefore R_k=T_k/T_(k-1) satisfies
 log R_k=log(m/k)+m log((k+1)/k)-N log(1+1/(m+1-k))+o(1), uniformly.
At k=j the log tends -x. For fixed integer h, subtract its value at j+h: derivative of m log((k+1)/k) is -m/[k(k+1)] -> -1/sigma²; other two derivative terms are O(1/j) and O(N/m²)=O(1/j), both vanish. Thus log R_(j+h)->-x-h/sigma². Multiplication of finitely many adjacent ratios (or inverses for negative l) gives stated weight relative to T_(j-1).

For domination on [j/2,2j], the leading log ratio is strictly decreasing with slope bounded above by a negative constant: first term derivative negative and last term negative, middle term derivative <=-m/[2j(2j+1)]. Uniform o(1) perturbation yields T_(j-1+l)/T_(j-1)<=exp(C|l|-c l²), fixed constants c>0,C. Outside this index window, 076's extraction bound and 079's far-tail argument give exp(-Omega(m)) relative sum: N/(m+1)=(1+o(1))m/j and log(k+1)-(k/j) has an order-one deficit for k/j outside [1/2,2], growing linearly for k/j large; error O(k log m) negligible since j logm=o(m). All weights multiplied by any fixed power of |l| remain summably dominated (far part has at most m indices). Hence total variation and moments by dominated convergence.

The theta register has exact analytic dual:
 put mu=1/2-sigma² x. Then
 Theta_sigma(x)=exp(mu²/(2sigma²))*sqrt(2*pi)*sigma *
    sum_(h in Z) exp(-2*pi²sigma² h²) exp(2*pi*i*h*mu).
This follows by completing the square and Fourier series of the periodized Gaussian (Gaussian integral). As sigma->0, original sum ->1+exp(-x) for fixed x, agreeing with 079. For sigma large the normalized dual sum is 1+O(exp(-2*pi² sigma²)), a smooth Gaussian continuum. Also exact quasi-period shift Theta_sigma(x+1/sigma²)=exp(x)Theta_sigma(x), by reindexing l+1. This yields the precise arithmetic drift between neighboring transition centers. The squared-prefactor regime (080), theta transition, and previous sharp staircase are three views of the same exact Hamiltonian enumeration; no analogy required in those identities. No claim of Chan-Pak full eventual spectrum or a result about digits of pi.
