# Fractional twin windows retain linear mesh accuracy on irregular samples

Combine [Littlewood's compact fractional inverse](https://github.com/eliottcassidy2000/math/blob/15ea9414a4e68fac3d5980c12add199b0be19e33/research/littlewood-hardy-littlewood-compact-fractional-window.md) with [the irregular sampling argument for an exponential window](https://github.com/eliottcassidy2000/math/blob/a5f95c595d99fac2ae1dfb14f70e543536210845/research/hardy-twin-compact-window-irregular-sampling-sharp-recovery.md). For 0<beta<1, let K(u)=exp(-u)u^(beta-1)/Gamma(beta) on 0<u<H, and zero elsewhere. Put G=K*f for normalized cumulative discrepancy f. Let arbitrarily placed t_j tend increasingly to infinity with late gap limsup h and sampled error limsup epsilon. For small h,epsilon the sharp worst-case bound over monotone cumulative models is

    limsup |f| = O_(H,beta)( h + epsilon^(1/(1+beta)) ).

In particular beta=1/2 keeps its 2/3 noise exponent even with irregular samples, and still incurs only *linear* mesh loss, not h^(1/3). One increasing sequence with vanishing log gaps and sampled cancellation suffices for the equivalent arithmetic criterion.

## Proof

By positivity, a bounded sample in [t+H/3,t+2H/3] bounds 1+f(t): its backward window contains [t,t+H/3], the kernel has a positive lower bound there, and monotonicity of the cumulative count compares the normalized value at u>=t with that at t, up to a fixed clock factor. This gives a crude bound on M=limsup |f| before using any inverse estimate.

Since K is decreasing on its positive support, its exact L1 translation modulus is

    ||K(·)-K(·-delta)||_1 = 2 integral_0^delta K(u) du = O(delta^beta)

for 0<delta<=H. The positive and negative parts each have integral equal to that near-end mass. Late interpolation to the nearest sample therefore gives limsup |G| <= epsilon+C h^beta M. Apply the continuous fractional inverse with exponent 1/(1+beta); its old-history term can be removed in the late limsup using the crude bound. We obtain M^(1+beta) <= C(epsilon+h^beta M). If the epsilon term is at least the second term this implies the desired noise bound; otherwise dividing by M gives M=O(h). This accounts for both terms despite the fractional continuity of the observations themselves.

## Sharpness

The continuous-observation cosine from the fractional inverse already gives the noise exponent. For sampling, even an exact aligned grid can be fooled by a sinusoid of frequency 2*pi/h and height c*h in f. Choose its phase so the nonzero complex Fourier multiplier of K gives a sine at the grid nodes. Every sample then agrees exactly with the zero-error model, but between nodes the discrepancy has size c*h. The phase rotation does not affect the monotonicity check: the derivative perturbation is uniformly small for small c and log V(exp(t)) has derivative tending to one. Integer rounding again gives negligible late reporting errors, not exact aliases asserted for integers. Thus neither exponent can be improved uniformly from these model data.

This is an arithmetic testing reduction, not a bound on the actual weighted twin-prime sum.
