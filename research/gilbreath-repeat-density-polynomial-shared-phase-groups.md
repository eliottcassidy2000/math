# Two distinct scales when repeat phases are shared in groups

The [one shared phase](https://github.com/eliottcassidy2000/math/blob/f214337676be1672ea49d5af0b5e4e48e432ca5e/research/gilbreath-distant-copy-repeat-density-exact-linear-term.md) and [independent phases](https://github.com/eliottcassidy2000/math/blob/a6893bba15f762db1dd2412c6b5edd69d1de5c2d/research/gilbreath-distant-copy-density-independent-internal-phase-cost.md) give different repeat-density coefficients. There is an exact interpolation at polynomial group sizes, and the linear term there is again independent of the marked offsets.

Fix a word H⊂Z with s≥2 marks. Partition m copies into m/g independent groups of g copies, with g dividing m. In each group draw one uniform phase for H and independent uniform translations for all g copies; other groups have independent phases and translations. Let G be the maximal gap of the full configuration, and define C=∫_1^(sm) −log Pr(G>1/u) du. Suppose log g/log m tends to α in (0,1). Then

    C = m [s log(m/log m) − (s−1) log(g/log g)
           + s log s − (s−1) log(s−1)] + o_H(m).

In particular the coefficient relative to m log m is s−(s−1)α. If g=m^α(1+o(1)), the next two terms are −m log log m and m[(s−1)log α + s log s − (s−1)log(s−1)]. This includes neither endpoint α=0 or α=1; at the endpoints the scales used below can merge or disappear.

## A fixed test arc and one group

Use v=1/u. Given the group's phase, let A(v,θ) be the forbidden set measure for one translation. The probability a group misses the arc is Q_g(v)=E[(1−A)^g]. If no two internal marks are within circular distance v, then A=s v; exceptional phases have measure O_H(v). Always v≤A≤s v. For v<1/s,

    (1−sv)^g ≤ Q_g(v) ≤ (1−sv)^g + O_H(v)(1−v)^g.

There is a separate collapse lower bound valid on 0<v<1. With δ=1−v, put the internal offsets in a short arc of length at most δ/(4g), by taking the phase in an interval of length c_H δ/g. The allowed translation length is then at least δ(1−1/(4g)). Thus Q_g(v)≥c'_H δ^(g+1)/g.

Let B_g(u)=−(m/g)log Q_g(1/u). The probability of a gap larger than v is at least the probability of missing a fixed arc. For the reverse comparison it is at most ms times the probability that all but one group miss that arc: condition on each possible named starting point and its entire group. Hence the negative log probability lies between B_g(u)−log(ms)+log Q_g(1/u) and B_g(u).

## Small scale, crossover, and middle interval

Put U_g=g/log g and U_m=m/log m. For fixed η>0, below ηU_g the last bounds replace the integral by m∫_1^(ηU_g) −log(1−1/u) du to error O_H(ηm)+o(m). In detail the collapse probability adds at most (m/g)(log g−log δ+O_H(1)) to the baseline; its integral is O_H(ηm)+o(m). The other direction drops a group and pays log(ms), whose integrated costs are o(m) on this shorter scale. This part contributes m(log U_g+log η+1) up to the stated error.

At u=tU_g for fixed t>0 the one-group bounds give

    −log Q_g(1/u) / log g → min(s/t, 1+1/t).

The rare collapse costs one phase per group, not one per copy. The named-point union bound is negligible on this scale after integration because U_g log m=o(m). On a fixed compact t-interval the bounds are uniform for dominated convergence. Thus from ηU_g to T U_g the contribution divided by m tends to the integral of this two-branch function.

Between T U_g and ξ U_m, with ξ>0 small and T sufficiently large depending on s, replace the negative log probability by sm/u, with integrated error O(ξm)+o(m). Indeed the exceptional correction to B_g is at most (m/g)O_H(u⁻¹ exp(C_s g/u)) by the two-term bound on Q_g. Its integral is o(m) if T>C_s, since exp(C_s g/u)≤g^(C_s/T). The error in replacing −m log(1−s/u) by sm/u also integrates to o(m). Dropping one group contributes O(g log m)=o(m), and the remaining named-point charge integrates to O(ξm).

## Large scale: the maximum over test arcs matters

At u=t U_m the groups have small hit probabilities. Within a group every two distinct named marked positions are pairwise independent uniform: for different copies use independent translations even conditioned on the phase; within a copy use the surjective torus map for two distinct offsets. A group therefore hits one arc with probability g s v+O_H(g²v²), and hits two disjoint test arcs with probability O_H(g²v²). Across independent groups the ratio of joint absence probability to the squared marginal is at most exp(O_H(m g v²)). This is 1+o(1) because g=m^(α+o(1)), α<1. Applied to order u disjoint test arcs, the empty-arc count has mean m^(1−s/t+o(1)) and variance at most its mean plus o(1) times its squared mean. Thus the negative log rate on the U_m scale is (s/t−1)_+, with the opposite inequality following from the named-point union bound. The same estimates are uniform in the tail u≥T′U_m for any fixed T′>s, giving an o(m) integrated contribution there. On a fixed compact t-interval away from zero they give boundedness for dominated convergence.

## Collecting the two transitions

Choose η<s−1<T. The small-scale integral of min(s/t,1+1/t) switches at t=s−1. Including the contribution below ηU_g and letting η↓0 gives, through T U_g,

    m[log U_g + s − (s−1)log(s−1) + s log T] + o(m)

in the iterated limit. The middle adds s m log(ξ U_m/(T U_g)). The large-scale integral from ξ to s is m[s log(s/ξ)−s+ξ]. Let ξ↓0; the auxiliary cutoffs cancel and give the displayed asymptotic. This compares correlation structures in a circle model. It proves neither a shortest modular repeat step nor that any prime-gap word occurs.
