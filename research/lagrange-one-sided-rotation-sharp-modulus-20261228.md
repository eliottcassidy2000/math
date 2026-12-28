# Sharp one-sided rotation modulus by bounded overlap

Let ω be irrational and C continuous on the unit circle. Suppose C(x+t) ≥ C(x)−At for 0≤t≤1, and write ε=∫(C(x)−C(x+ω))_+ dx. The opposite one-sided slope convention is equivalent by reflection. For a continued-fraction denominator q of ω,

    osc(C) ≤ O(A/q + q ε).

There is a direct proof without Fourier inversion. Moreover as ε/A tends to zero, the right side optimized over convergent denominators is sharp up to absolute multiplicative constants for this class of abstract profiles. This does not establish a hypothesis about any progression-free extremal function.

## Overlap proof of the upper estimate

The q orbit points lω, 0≤l<q, are each within 1/q of their associated point on the rational q-grid, since |ω−a/q|<1/q². Thus they have covering radius at most 3/(2q). Translates of any interval of length 1/q by those points have multiplicity at most four (or a harmless larger absolute constant), since membership puts the associated q-grid point within an interval of length 3/q.

For q sufficiently large, take I of length 4/q immediately after a maximizer of C, and J of the same length immediately before a minimizer. On I the function is within 4A/q of its maximum; on J it is within 4A/q of its minimum, by the one-sided inequality applied forward to the minimum. Choose 0≤l<q so that the midpoint of I+lω lies within 3/(2q) of the midpoint of J. Then some interval E⊂I∩(J−lω) has length 1/q. For x in E,
    osc(C)−8A/q ≤ C(x)−C(x+lω) ≤ Σ_{j<l} (C(x+jω)−C(x+(j+1)ω))_+.
Integrating E and using bounded multiplicity of its translates gives (osc(C)−8A/q)/q ≤ 4ε. Small q are immediate using osc(C)≤A. The key is that the telescoping errors share one interval whose actual rotated copies have bounded overlap: estimating every error on the whole circle would lose a factor q.

## Matching examples, including large partial quotients

For any convergent denominator q_j, a single cosine of frequency q_j and amplitude c min(A/q_j, ε q_(j+1)) satisfies the slope bound and has positive shortfall at most ε for small absolute c. Indeed the derivative has magnitude at most 2πq_j times the amplitude, and the integrated positive difference is 2/π times the amplitude times |sin(πq_jω)|. The continued-fraction bound ||q_jω||≤1/q_(j+1) then applies. One can add a constant to make the profile positive.

Choose j with q_(j−1) q_j < A/ε ≤ q_j q_(j+1), which exists once ε/A is small. At frequency q_j the lower bound is c A/q_j; at frequency q_(j−1) it is c ε q_j. Thus the supremum oscillation is at least a constant times A/q_j+ε q_j. The upper bound at q_j matches this quantity. In particular Optimized [A/q+qε] is the correct modulus up to constants even when no denominator is comparable to sqrt(A/ε). For bounded partial quotients it reduces to square-root behavior; no bounded-type assumption is needed for the two-frequency statement.

The usefulness for a one-sided cubic phase argument is limited and explicit: if the physical profile has the one-sided slope and the positive mean discrepancy goes to zero, then its oscillation vanishes. The sharpness examples are abstract cosine profiles, not physical sparse-set densities, and do not supply the missing square-mean or cubic hypothesis.
