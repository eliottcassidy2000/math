# Eventual exact half-circle selectors for dyadic modulo-three waves

Cycle 51/223. [Source 207](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound) bounds arbitrary low-degree polynomials. Here we only study symmetric word functions periodic in weight modulo a dyadic D, and sharpen their own finite optimizing geometry; no claim about nonsymmetric polynomials is made.

## Theorem
Let X~Bin(n,1/2), D=2^a≥4 and ω=e^(2πi/3). For f:{0,...,D−1}→{−1,1}, maximize |E f(X mod D)ω^X|. Let k* be the unique integer modulo D closest to 2D/3, and λ=cos(π/(3D)). If n≥10 D² log D, **every** maximizing f is a positive/negative half-circle selector in the order of residues k*r mod D: + on D/2 consecutive sites in this cyclic order, − on the rest. It need not be the same rotation for all n. Moreover the optimum is

    λ^n [ 2/(D sin(π/D)) + O(D·(cos(5π/(3D))/λ)^n) ],

where the implied absolute constant can be taken as one. Thus the leading symmetric constant tends to 2/π; the next even harmonic is eliminated exactly by the forced half-turn antisymmetry.

## Proof
Use discrete Fourier expansion f(r)=Σ_k fhat(k)e^(2πikr/D). Then the expectation is Σ_k fhat(k) z_k^n, z_k=(1+e^(2πi(1/3+k/D)))/2. The maximum |z_k| occurs uniquely at k*, with |z_k*|=λ. Because D is even and 2D≡±1 mod3, k*=(2D±1)/3 is odd and invertible modulo D. Every else has modulus ≤cos(2π/(3D)). All |fhat(k)|≤1. Dividing by λ^n, the magnitude differs from |fhat(k*)| by at most
`E=D[cos(2π/(3D))/λ]^n ≤ D exp(−π² n/(6D²))`.
The inequality follows by integrating tan t≥t between x=π/(3D) and 2x.

In the cyclic k*-order, up to conjugation, D fhat(k*) is a sum of D unit roots with chosen signs. For any direction θ, its largest projection over signs is Σ_r |cos(2πr/D−θ)|, attained by the half-circle choice (with arbitrary tie signs at zero). The vector of a half-circle choice has magnitude M=2/sin(π/D) by the geometric series, and its arguments are equally spaced by 2π/D. The largest projection in direction θ is M cos δ, where δ is distance to the nearest such argument, 0≤δ≤π/D.

A sign pattern which is not a half-circle has a uniform strict gap. Take θ to be the direction of its sum; if the sum vanishes the gap is immediate. If δ≥π/(2D), its length is at most M cos(π/(2D)), giving normalized loss at least (M/D)(1−cos(π/(2D)))≥1/(π D²). If δ<π/(2D), every root projection has magnitude at least sin(π/(2D)); since the sign pattern is not the half-circle projection maximizer it mismatches at least one root and loses at least 2sin(π/(2D))/D≥2/D². Hence every non-half-circle loses at least 1/(πD²) below M/D. With n≥10D² log D we have 2E<1/(πD²), so none can maximize the actual objective.

Finally a half-circle f obeys f(r+D/2)=−f(r) (k* odd), hence all even Fourier modes vanish. Every other odd frequency is at circular distance at least 5/(3D) from zero in 1/3+k/D, giving modulus ≤cos(5π/(3D)); this uses D≥4. All surviving subleading coefficients have modulus ≤1. Applying the triangle inequality to any half-circle gives the stated two-sided expansion for the maximum (constant at most one). This does not settle which rotation wins at finite n.

## Three historical roots
- [July S-arc overlap Fourier law](https://github.com/eliottcassidy2000/math/commit/b51782c3add10aedaf3d834196c586a154e9bdf2): a named cyclic arc carries a definite frequency register, rather than a uniform scalar blur.
- [June rational-cosine resonance/bisector ladder](https://github.com/eliottcassidy2000/math/commit/3c1000cca68d920058f1c1cd465897da97cf2289): rational period and angular extremality must remain separate; the phase-lock gap here makes the angular step rigorous.
- [August Rule30 slack-phase dyadic wrap atlas](https://github.com/eliottcassidy2000/math/commit/c0662e7238e9333bfaa939cde0ade3f95487dc4e): the surviving half-turn bit erases the entire even-frequency shore, an exact example of a dyadic phase register.
Peer Shannon's Dickson two-torus count distinguishes split and nonsplit residues; here the odd/even Fourier modes similarly distinguish which secondary phase survives. The binomial ensemble is not the consecutive-prime gap process, and no Gilbreath, Rule30 or arbitrary low-degree correlation theorem is deduced.
