# The Artin probability slack lowers the uniform-bin constant to 2980Δ

The [common-normalizer audit](https://github.com/eliottcassidy2000/math/blob/8349840133e754c6c57c39e59877c43bee0b64cd/research/heraclitus-artin-common-normalizer-uniform-mesh-optimum.md) keeps the original normalizer B for conservative reuse. A source inequality actually leaves a certified margin in **every** uniform bin. Using that margin, the coefficient **7000Δ** from the [mesh audit](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md) becomes **2980Δ** under the same uniform-bin hypotheses. The unnormalized profile, deterministic input, and damped mass are unchanged.

## Where the factor enters

In [M35510, lines 113–128](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L113-L128), the probability sum is bounded by `q=(2/5) exp(Δ/2)` **before** being relaxed to 1. Thus multiply the weights of every bin by `1/q`. Their supports and positivity are unchanged and all sums still satisfy the hypothesis of [M34637.w544590](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M34637.lean#L15-L42). In [the uniform caller](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L137-L157), this means the assembled profile becomes `(B/q)W` rather than BW. Divide its quadratic estimate by `(B/q)²`.

The bin tolerance sum before that division is multiplied by just `1/q`: the average in M34637 uses one weight in each local tolerance. The resulting normalized bin contribution therefore gains a factor q. The normalized residual exponential has a term independent of the assembled profile and one proportional to its damped mass. They gain q² and q, respectively. The mass-product main term is unchanged.

Write `H=u²(A log M+δM)+(1+A)u` as in the mesh audit and use its explicit pre-absorption coefficients. The resulting bound for correlation minus the main term is at most

`Δ H [ (6570 q · |G| + (25/4)q²)/c1² + 320q · |G|/c1 ]`.

Because Δ≤1/4, we have q≤(2/5)exp(1/8)<2833/6250. For the last inequality, the sum through the fourth Taylor term plus the fifth term times 48/47 bounds exp(1/8) from above and is less than 2833/2500. At q=2833/6250 the two coefficients after bounding |G|≤|G|+1 are less than 2980 and 146 respectively. Hence the same form as in the source caller is bounded by `2980Δ (|G|+1)(1/c1²+1/c1)H`.

This uses the uniform common normalizer (only its scalar value changes) and the exact mass slack already present in the pinned proof. It does not use arbitrary mesh placement or tighter estimates of actual bin masses. It is a paper proof from the displayed source estimates, not a checked Lean patch, a new prime bound, or reconstruction of an absolute shtuka.
