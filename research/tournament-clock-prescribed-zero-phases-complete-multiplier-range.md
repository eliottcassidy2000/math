# Exact Floquet multiplier range for a prescribed zero-phase pattern

The [sharp odd/even count](./tournament-clock-locked-phase-sharp-band-edge-distinction.md) asks how many phases one locked mode can kill. The inverse problem has a complete solution: prescribe the actual zero pattern, and the gap lengths determine the **entire** range of locked multipliers for adjustable positive masses.

Fix d/τ=D≥2, λ>0 and a nonempty prescribed zero set in the cyclic p-phase circle. Adjacent zeros are impossible. Let ℓ₁,…,ℓ_k≥2 be the cyclic distances between successive zeros. In the following, the multiplier relates the outgoing height at a zero to the outgoing height one full period later, and all zero phases are exactly the prescribed ones.

- If every gap is 2, the only multiplier is (−1)^k.
- If exactly one gap is 3 and all others are 2, put σ=(−1)^(p−k). Every nonzero multiplier of sign σ occurs, without a magnitude bound. The opposite sign occurs exactly for magnitudes in (1/D,D).
- In every other case (a gap at least 4, or at least two gaps of length 3), **every nonzero real multiplier** occurs.

This strengthens the existence of hyperbolic examples to a full classification. In particular at odd p with the maximum floor(p/2) zero phases the two signs have genuinely different achievable trace ranges; one is unbounded and the other remains below D+1/D in absolute value away from its band endpoint.

## One gap, one free product

At a gap of length ℓ between zeros normalize the first interior height to 1. Write the remaining interior heights arbitrarily as nonzero reals. The outgoing height after the right zero is minus the final interior height by the recurrence at the zero. At an interior site j the required coefficient is c_j=(x_(j−1)+x_(j+1))/x_j, and a positive mass realizes it exactly when c_j<D. At zero sites choose any positive mass; it does not affect the recurrence there. Amplitude rescaling of a whole gap leaves all these coefficients unchanged.

For ℓ=2 the multiplier is −1. For ℓ=3 the second height is t≠0; the two coefficients are t and 1/t. If t<0 they are both admissible with no magnitude bound, yielding a positive multiplier. If t>0, admissibility is exactly 1/D<t<D, yielding the restricted negative multiplier.

For every ℓ≥4, alternating signs with arbitrary nonzero magnitudes give all coefficients negative, and hence an outgoing multiplier of sign (−1)^(ℓ−1) with arbitrary magnitude. For the opposite sign, take the first two heights positive and equal to 1, then alternate, again with the last magnitude arbitrary. The only possible positive coefficients are at most 1, even when that arbitrary last value is the third interior height. Thus all such gaps support both signs and all magnitudes.

Scale successive normalized blocks by their incoming heights and multiply their one-gap factors. If two length-three gaps are available, use the restricted negative factor −1 in one and the unrestricted positive factor in the other to choose any desired magnitude on the otherwise restricted sign. If a gap of length at least four is available it alone supplies both signs and all magnitudes. If all gaps are 2 except one length-three gap, the single-gap constraint survives unchanged up to the fixed sign from the length-two gaps. This gives the exact list above, and closing the periodic mass profile extends the locked solution globally without inserting any extra zeros.
