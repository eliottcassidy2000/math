# Every radical frequency of the Gilbreath length bias survives

The [length residue spectrum](https://github.com/eliottcassidy2000/math/blob/c8c058d55ca06cb536ef6b2524de6bfdbde0dc30/research/gilbreath-sign-conflict-length-residue-spectrum.md) proves that the smooth harmonic correction C(q,a) depends only on a modulo rad(q). The converse is sharp in the Fourier sense: all frequencies allowed by that radical actually appear.

For j≠0 mod q let z=exp(2πij/q). Use the convention that Fourier coefficients average over a against exp(−2πija/q). Then

    Ĉ(q,j) = c_q(j)/φ(q) · [−log(1−z)−z],

where c_q(j) is the Ramanujan sum and the complex log is the principal branch. To see this, use the harmonic cutoff definition of C(q,a). The a-independent terms disappear. In each summand replace a by b−h; averaging over reduced b gives c_q(j)/φ(q) times z^h/h. The Dirichlet-convergent sum starts at h=2, giving the formula by Abel's theorem.

There is no accidental zero in the bracket. After division by z² it equals ∫₀¹ t/(1−tz) dt, whose real part is strictly positive: Re(1/(1−tz))=(1−t Re z)/|1−tz|². The support is therefore exactly c_q(j)≠0. For q=∏p^e, CRT factors the Ramanujan sum. The local sum is the sum over all residues minus the sum over multiples of p, hence zero exactly when p^(e−1) does not divide j. Consequently the support is precisely the multiples of q/rad(q) (excluding 0 for the centered function). In particular its least additive period is exactly rad(q), not a proper divisor.

For example at q=12, the centered correction has exactly five nonzero frequencies, j=2,4,6,8,10. Removing any of them strictly changes the profile. This is a rigorous readback statement, not a claim that all residues give different individual values.

The missing h=1 term has a visible effect on amplitudes even though it creates no additional zero. It is analogous to preserving the named predecessor in the signed table wedge: the radical is the smallest periodic register that can retain the correction, and its proper Fourier subbanks lose information. The result concerns the wheel correction, not consecutive-prime windows or new estimates for primes.
