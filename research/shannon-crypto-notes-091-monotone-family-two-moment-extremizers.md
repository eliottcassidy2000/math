# Monotone random families: exact two-moment envelope for repeated survival

Source inspiration: [000091](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000091-monotone-attacks-early-warning/README.md). Abstract mathematical transfer only: random downward-closed families of finite samples; no attack construction or applied test procedure.

Fix a random environment Z. Inside it let independently drawn objects be accepted in groups according to a hereditary property: if a finite list is accepted, every sublist is accepted. Write X=P(a block of length m is accepted | Z). For r disjoint independent blocks in that same environment, the probability of acceptance of their concatenation is at most E X^r. The power must be taken before the environment average; repeated draws conditional on Z need not be independent unconditionally.

For a [0,1]-valued X with mean μ and second raw moment ν (μ²≤ν≤μ), define a=(μ−ν)/(1−μ), b=ν/μ. For 0<μ<1 and integer r≥2, exactly
  μ b^(r−1) ≤ E X^r ≤ [(1−μ)a^r+μ−a]/(1−a).
The lower extremizer is supported on {0,b}, mass μ/b at b. The upper is supported on {a,1}, mass (μ−a)/(1−a) at 1. At μ=0 or1 the law is deterministic. At ν=μ² both become the constant μ, and at ν=μ both are the endpoint Bernoulli law. For r>2 the extrema are unique up to null sets.

Proof. Interpolate x^r by a quadratic L at 0 and with a double contact at b. The Hermite remainder has sign x(x−b)^2≥0 since the third derivative is nonnegative (strict away from coincidences for r>2). Thus L≤x^r, and E L depends only on μ,ν. Evaluate at the {0,b} law to obtain the lower bound. Likewise interpolate by U with double contact at a and simple contact at 1; remainder sign (x−a)^2(x−1)≤0 gives U≥x^r. Evaluate at {a,1}. For integer powers this argument holds even when a=0 or b=1; strictness follows from divided differences of x^r, or by the same remainder on the positive part of the interval. The claimed probabilities give exactly the two moments by direct substitution.

The upper bound on concatenated survival is attained in an ordinary continuous sampling model: conditional on X, accept a list iff every element lies in [0,X^(1/m)] ⊂ [0,1], sampling uniformly. This is hereditary and concatenation survival is literally X^r. Hence the worst-case two-read envelope is exact, not a loose Jensen correction. Its upper limit as r grows is (ν−μ²)/(1−2μ+ν), a persistent environmental atom. Unless variance vanishes, observing the mean alone gives no exponential-decay guarantee; even retaining both moments bounds but need not remove that atom. The lower bound applies to the power moment (not arbitrary hereditary concatenation). If concatenation is the intersection of block-success events, both bounds are exact.

Example μ=1/2, ν=1/3: the extremizers have supports {0,2/3} and {1/3,1}. Upper survival tends to 1/4 although the independent prediction 2^(−r) tends to zero. This is a precise local/global gluing distinction.

## Cross-links
- [cubic-wheel-full-histogram-and-moment-transition.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-full-histogram-and-moment-transition.md)
- [delayed-mod-eight-chart-fourth-moment-compatibility.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-mod-eight-chart-fourth-moment-compatibility.md)
- [coupled-residue-seed-and-three-moment-lift.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coupled-residue-seed-and-three-moment-lift.md)
The cubic wheel histogram has a second-moment crossover; the delayed mod-eight chart needs a compatibility bit beyond separate moments; the three-moment residue seed preserves a common witness. Here an explicit two-point measure is the exact missing higher-moment environment. Peer connection: the biased annealed forest-overlap result distinguishes fixed powers and annealed flag mixing; this theorem is a universal sharp moment analogue without assuming that forest geometry.
