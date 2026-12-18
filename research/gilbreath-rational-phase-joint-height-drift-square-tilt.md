# Joint height and drift cuts give a second resource tilt for rational phases

The [physical drift product law](https://github.com/eliottcassidy2000/math/blob/42fc908f4bd8e3072b8bd5a50169182e0fd827f8/research/gilbreath-rational-phase-resource-product-law.md) weights a phase's least multiplier J by 1/J. One can add a bound on the initial peak and still keep an independent product law, provided the peak budget is large relative to the drift budget. This isolates the cost of the other geometric axis.

Fix one mask. Count distinct nonzero reduced phases whose **least drift** is ≤X and which have a valid lift at that drift with peak ≤Y. Write h=bJ for phase a/b. The least possible peak is |a|J plus an offset between 2 and 2 rad_odd(h)+2: fixing the difference δ=aJ, the smaller height is a positive even integer in a single CRT class modulo 2 rad_odd(h). Thus the offset is at most 2h+2. The condition |a|J≤Y is necessary, and |a|J≤Y−2X−2 is sufficient when h≤X. In particular for X,Y→∞ with X=o(Y), both boxes squeeze to the same leading count:
```
# phases ~ (2XY/ζ(2)) E[J^(-2)].
```
For each fixed finite wheel pattern J=j, the two reduced-coordinate bounds are b≤X/j and |a|≤Y/j, so primitive lattice counts divide area by j², not j. The error from replacing Y by Y−2X−2 is negligible in this regime. The same leading law holds if lifts at arbitrary drifts ≤X are allowed instead of just at the least drift: every such lift has multiplier a multiple of J and peak at least |a|J, while the least admissible lift already establishes the same lower region.

Thus under this joint resource cutoff the prime indicators remain independent with probabilities (q_p/p²)/(1−q_p+q_p/p²), where q_p is the denominator-box inclusion probability in the linked product law. When X and Y are comparable, this proof gives only a bracket: the CRT offset can then consume a positive part of the height budget, and is not a function of the prime indicators alone. This counts admissible wheel phases, not actual consecutive-prime runs.
