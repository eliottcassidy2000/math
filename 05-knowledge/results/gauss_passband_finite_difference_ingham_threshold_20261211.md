# An Ingham threshold for finite-recurrence reference tails

[Euler's periodic-tail obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797026855873589) and [quasianalytic extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797026874843589) used a lattice pole expansion. The frequency lattice is unnecessary. Finite differences remove the reference tail before taking the Fourier transform, and leave a point-mass witness to the nonzero plateau. This excludes finite sums of periodic reference functions with **arbitrary, possibly incommensurable periods**, at every divergent Ingham weight. It is only a constraint on the continuum window, not a zero estimate or GRH proof.

## Statement

Use the Fourier convention in which δ₀ transforms to 1. Let f be locally integrable of at most polynomial growth and suppose its Fourier transform is the nonzero constant C on a nonempty open interval I, in the distribution sense. A reference u is allowed if a nonzero finite translate combination D=Σ_j a_j τ_{t_j} makes Du compactly supported and locally integrable. Take u locally integrable of polynomial growth. If θ:[1,∞)→[0,∞) is bounded nonincreasing, tends to zero and ∫₁∞ θ(r)dr/r=∞, then

    ∫_{|x|≥1} exp(|x| θ(|x|)) |f(x)−u(x)| dx = ∞.

The same conclusion holds for any reference with Du merely exponentially or Ingham-weight integrable for the indicated weight. For the continuum optimizer take f(x)=|x|σ(x), C=2J_* in Euler's normalization. One may allow reference tails u(x) for x>0 and x<0 given separately by finite sums of polynomial multiples of periodic functions. A term of degree d with period P is killed away from the seam by (τ_P−1)^(d+1). Multiply these differences across the finite list of terms and both half-lines. This produces a valid D without a common period. In particular the conclusion concerns approximation of σ by any finite sum of periodic functions with the mismatch measured using the factor |x|. It includes, for example, θ(r)=a/(log r log log r) eventually, for every a>0.

## Proof: keep the atom, discard the bulk recurrence

Suppose the displayed weighted integral is finite and write h=f−u. Set μ=D(f−Cδ₀)=Dh+Du−C Dδ₀. This is a finite measure with a spectral gap on I, since translation only multiplies the Fourier transform by an exponential polynomial. It is not zero: Dh+Du is absolutely continuous, while C Dδ₀ is a nonzero atomic measure (combine equal shifts first).

Smooth μ by any nonzero compactly supported smooth test function η. The result v is still nonzero: the entire transform of η has isolated real zeros, and the continuous Fourier transform of a nonzero finite measure is nonzero on some open set. Thus the transforms' product is not identically zero. This also preserves the spectral gap. All terms of v except the smoothed translates of h are compactly supported in the compact-seam case. In the more general weighted case handle Du like h.

If β bounds the total support radius of the smoothing and shifts, then when |x|=r>2β every contributing y has r−β≤|y|≤r+β. By monotonicity,
    |y| θ(|y|) ≥ (r−β) θ(r+β) ≥ ½ r θ(2r).
The weighted L¹ bound on h proves the pointwise bound |v(x)|≤K exp[−½ r θ(2r)], changing K to absorb bounded x. The new weight ϑ(r)=½θ(2r) still has divergent integral. Apply the one-dimensional spectral-gap form of [Ingham's theorem, as stated in Bhowmik–Ray–Sen Theorem 2.2(a)](https://arxiv.org/pdf/1605.09616#page=4) to the inverse Fourier transform of v in the dual variable. Here v̂ is L¹ because η is smooth and compactly supported, hence η̂ is Schwartz, and μ̂ is bounded. Fourier inversion therefore meets the theorem's L¹ hypothesis in the dual variable. It yields v=0, a contradiction.

## Sharpness for the plateau identity alone

For the convergent integral ∫θ(r)dr/r<∞, the first variation *without the constraint* f(x)=|x|σ(x), σ(x)∈{−1,+1}, does not imply this obstruction. Use the existence direction of the same Ingham theorem with weight 4θ(r/2)+8log(e+r)/r (modify a bounded initial segment if necessary). It gives a nonzero smooth compactly supported frequency bump B with inverse transform bounded by the corresponding exponential. Modulate B to make its integral nonzero; this translates its inverse transform by a fixed amount and retains a bound by exp(−r θ(r))(1+r)^−3, since for a fixed translation and large r the shifted radius lies in [r/2,2r], so θ evaluated at half that radius is at least θ(r). Convolve B with the indicator of an interval wide enough that every x in the desired bounded passband sees the entire translated bump. This convolution is a nonzero plateau there. In physical coordinates its inverse transform is the product of the decaying bump transform and a bounded sinc factor, and hence is integrable even with the original exponential weight. Taking u=0 is now possible. This sharpness concerns the linear plateau condition only, not the optimizer with a sign constraint.
