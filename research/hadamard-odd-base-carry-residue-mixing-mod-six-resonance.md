# Odd-base carry residues have one dominant resonance

Extend [the q-ary carry parity formula](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md) to any fixed modulus M≥2. For odd prime base q, write a=q(q+1)/2 and γ=q^(3/2), and let θ=2π/M. The kth-root limsup of the total variation of the carry count modulo M from uniform is ρ/q², where

    ρ = γ, if a cos(θ/2)≤γ;
    ρ = a cos(θ/2)+sqrt(a² cos²(θ/2)−γ²), otherwise.

The dominant Fourier mode is defective only for **ternary carries modulo six**. There, the exact leading TV is k 3^(−k/2) times 2/3 at even k and 4/(3√3) at odd k, with an O(3^(−k/2)) absolute remainder. The extra k distinguishes mod six from parity on the same base.

Proof. At z=exp(iφ), divide the carry matrix by exp(iφ/2). Its characteristic polynomial has trace 2a cos(φ/2) and determinant γ². For 0<φ≤π its spectral radius is the function above, nonincreasing in φ. The carry polynomial takes the 00 entry of its kth power, subtracts q^k, and divides by q^k(q^k−1)/2. The subtractive term is exponentially smaller than the least possible spectral scale γ^k. The leading matrix powers do contribute to the 00 entry: for a simple leading eigenvalue the coefficient is nonzero because the 00 entry a is not the other eigenvalue (the two off-diagonal entries have nonzero product). In the equal-modulus case the two distinct phase terms have nonzero mean-square limsup and cannot both disappear. Fourier inversion and the primal test given by one Fourier character give the stated kth-root rate.

A repeated eigenvalue requires cos φ=8q/(q+1)²−1. This is rational; if φ is a rational multiple of 2π, the algebraic integer 2cos φ is then an integer. For odd prime q the only solution is q=3 and φ=π/3 or its conjugate (check 2cos φ∈{−2,−1,0,1,2}). If M is a multiple of six greater than six this mode is not dominant, because a smaller frequency has larger spectral radius.

For q=3 and M=6, set z=exp(iπ/3) and Λ=3√3 exp(iπ/6). The defective first-frequency 00 power is Λ^k(1−ik/√3), since the nilpotent part squares to zero. The other frequencies, except its conjugate, are bounded by O((3√3)^k). Fourier inversion gives
     
    P(C≡r mod 6)−1/6
       = [2k/(3√3)] 3^(−k/2) sin(kπ/6−rπ/3) + O(3^(−k/2)).

The sum of the six absolute sines is 2√3 for even k and 4 for odd k; divide by two to obtain TV. [Integer residue replay through k=100](https://github.com/eliottcassidy2000/math/blob/f8cc65f4c5b0872a61286fd581610e9f4784fc0a/research/hadamard-ternary-carry-mod-six-resonance-check.js). This mixes formal register-slot carry counts, not prime marks or actual apex values.
