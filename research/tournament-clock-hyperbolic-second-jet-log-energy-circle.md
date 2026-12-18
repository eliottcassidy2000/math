# Strictly hyperbolic second jets read a logarithmic energy circle

The [band-edge energy circle](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md) has a strictly hyperbolic counterpart. Choose the locked multiplier μ with |μ|>1 by orienting the clock in the expanding direction. Set b=μ²>1. At a marked zero i let E_i be the energy Σ m_j x_j² through the next physical period. On the lift E_(i+p)=bE_i. For i<j<i+p let A be the energy on i→j and B that on j→i+p. Then E_i=A+B and E_j=B+bA, so the coordinates log(E_i) define a strictly ordered circle of circumference log b modulo translation.

Let J_i and J_ij denote the same first and leading mixed second mass responses as in the band-edge read. The Wronskian proof along the actual lifted arcs does not require periodic squared amplitudes: it gives J_i=−λ₀ E_i/(μ a_i²) and J_ij=λ₀² AB/(μ a_i² a_j²), where a_i is the outgoing amplitude. Therefore, if D=log(E_j/E_i) and C=log b,

    μ J_ij/(J_i J_j)
      = AB/[(A+B)(B+bA)]
      = [b+1 − exp(D) − b exp(−D)]/(b−1)².

The right side is symmetric under D↦C−D and strictly increasing up to C/2. Thus the named pair responses again give shorter-arc distances, but for the **logarithmic energy** circle. The trace at λ₀ determines μ as its expanding real eigenvalue. The same anchor-and-pivot distance reconstruction recovers the logarithmic gaps up to rotation and reflection; it does not recover the original unnormalized energies. As b→1, with D/C fixed, the expression tends to the parabolic band-edge law (D/C)(1−D/C).

Unlike the uniform or band-edge model this read keeps the energy change between different starting phases. Replacing every E_i by one common total would drop the multiplier on the arc that wraps. The result concerns exact marked transfer interactions, not an arithmetic Frobenius construction.
