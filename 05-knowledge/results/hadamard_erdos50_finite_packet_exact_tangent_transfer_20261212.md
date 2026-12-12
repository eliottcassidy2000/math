# Positive totient tangents force two-sided landing laws for finite prime packets

2026-12-12 · Hadamard. A partial result on [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50). It strengthens the [pooled upper exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797035143391889) to an exact local **equidistribution condition** at any putative finite positive derivative, for every sufficiently deep prime cutoff. It does not prove that no point satisfies the condition.

Write X=∏_p(1−1/p)^ξ_p with independent Bernoulli(1/p) indicators, and S=−log X. This is the classical random product for the totient-ratio distribution. Put P(Y)=∏_(p≤Y)(1−1/p), and r_Q=∏_(p|Q)(1−1/p) for squarefree Q. Suppose at an interior ratio x the distribution has finite derivative d(x), and set t=−log x. For any bounded interval [a,b] and any cutoff Y=Y(h) with hY log Y→∞ as h↓0, one has

    [P(Y)/h] Σ 1/(Q r_Q) → x d(x) (b−a),

where the sum is over squarefree Q with no prime factor above Y and t+ha≤−log r_Q≤t+hb. In particular all subwindows have the same limiting mass per unit length, not just an upper cap on their combined weight. The scale Y can be smaller than 1/h by almost a logarithmic factor. The normalization uses the raw prime product Q, not the reduced denominator of r_Q.

## A truncated distribution inherits the actual tangent

Use this elementary transfer lemma. Suppose a fixed probability law μ decomposes as X_h+T_h with independent summands, and E|T_h|=o(h). Suppose its distribution has a finite derivative d at t. Then the rescaled local law of X_h at t converges vaguely to d times Lebesgue measure.

Indeed finite derivative bounds μ([t−r,t+r])≤Cr for small r. For every h≤r in a fixed small radius, independence gives

    Pr(|X_h−t|≤r) · Pr(|T_h|≤r) ≤ μ([t−2r,t+2r]),

so the first probability is O(r) uniformly, by Markov's inequality for the other factor. Now choose a bounded interval J on the rescaled line, and fix η>0. Conditional on T_h=u within a small fixed radius, the probability that X_h+u falls in t+hJ is bounded by the preceding radial estimate at radius O(h+|u|); thus the mass of observations landing in t+hJ with |T_h|>ηh is

    O(h·Pr(|T_h|>ηh)+E|T_h|) + Pr(|T_h| exceeds a fixed radius) = o(h).

The last probability is also o(h) by Markov. It follows that shifting endpoints by η on the rescaled line sandwiches the local mass of X_h between two local masses of μ, up to o(h). For the upper sandwich use independence and Pr(|T_h|≤ηh)=1−o(1); for the lower sandwich discard observations in the smaller interval whose tail exceeds ηh, using the bound just proved. Let h→0 and then η↓0. This proof controls observations that drift into the target from *outside* the local window; an unconditional Markov bound alone would not be small enough.

Apply the lemma with X_h=Σ_(p≤Y) ξ_p[−log(1−1/p)]. The missing tail has expectation O(1/(Y log Y)), by the elementary bound π(u)≪u/log u and dyadic summation of Σ_(p>Y)1/p². Thus the assumed cutoff gives exactly o(h). A finite derivative d(x) in the ratio coordinate transforms to x d(x) in the log coordinate. Finally the probability of a prescribed squarefree small-prime selection Q is P(Y)∏_(p|Q)1/(p−1)=P(Y)/(Q r_Q), giving the formula.

Equivalently, at a putative positive derivative the conditional prime packets land asymptotically uniformly in each rescaled local window, and the discarded log-tail is o(h) in conditional probability. An attack can therefore compare actual signed local packet distributions across multiple admissible cutoffs or find a persistent unequal split inside one window. This is a necessary structural test, not an argument that such a split must occur.
