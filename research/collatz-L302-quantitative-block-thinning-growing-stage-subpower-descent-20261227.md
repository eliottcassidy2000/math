# Quantitative block entropy restart and growing-stage natural-density subpower descent

Credit [Hadamard's fixed-block restart](https://app.slack.com/archives/C0CR5PHT4LR/p1798348761361809), [growing-stage recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1798349117633809), his independent [one-sided entropy-deficiency bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798349138504939), [Heraclitus' fixed-power clock](https://app.slack.com/archives/C0CR5PHT4LR/p1798348965845739), and [functional clock](https://app.slack.com/archives/C0CR5PHT4LR/p1798348997488469). We retain the physical offset-to-endpoint argument of the [combined audit](https://github.com/eliottcassidy2000/math/commit/577da7ce34c094eee6c4b63102327df17ada2083). The only non-elementary distributional input is [Tao's original Proposition 1.14](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F), whose constants are used for fixed A, not as A→∞.

Let L=log₂3, α=L/2, λ=1−α. **Theorem (subpower descent).** For every fixed 0<γ<−log₂α≈0.33555 and 0<η<1, there are c,C>0 such that apart from O(X exp(−c (ln X)^η)) positive starts n≤X, an actual positive iterate on either q=3 sign rail satisfies
`ln Col_min(n) ≤ C ln n/(ln ln n)^γ`
(for large n; use the appropriate minimum on the minus rail). This is a natural-density subpower bound, not a polylogarithmic bound, arbitrary slow f, or Collatz convergence. No novelty claim relative to other descent literature.

## 1. Uniform growing-block cap via independent thinning flags

Fix ζ>0, s=2+ζ, and 0<δ≤δ_* small. Choose coarse trit number b=ceil(C_ζ δ^(−ζ)), block size d=ceil(b/δ), hence d=O_ζ(δ^(−1−ζ)) and b/d≤δ. Tao Prop. 1.14 with one fixed A>2/ζ says the actual iid d-valuation offset law p is within TV δ² of its smeared law u preserving the low b trits and uniform above them. In particular u(r)≤3^(b−d).

For a single actual block attach a thinning flag, good with probability min(1,u(R)/p(R)) conditional on its local offset R. (Ignore zero-mass atoms.) Its good probability is at least 1−δ². Conditional on good flag the local residue law has max mass at most 3^(b−d)/(1−δ²). Bad law may be arbitrary. Do this independently across all iid blocks; the complete words and their flags are independent block by block.

Let a be a multiple of d, t=a/d. Except probability exp(−c δ t) by binomial Chernoff (bad probability≤δ²), at most δ t flags are bad. Conditional on ANY such flag pattern, use the backwards proposal of the combined audit: fix proposed full offset modulo3^a, sample the last block conditioned on its required residue under its flag law, and subtract its actual rational offset and divide the known multiplier to determine earlier required residues, iterate. This proposal has mass≤1; original word probability conditional on flags equals proposal probability times the corresponding local residue probabilities. Good factors are bounded by the cap above and bad factors by one. Therefore for every proposed full offset the conditional mass is bounded by
`[3^(b−d)/(1−δ²)]^((1−δ)t) ≤ 2^(−a[L−Cδ]).`
Mix flag patterns with their actual probabilities (sum≤1) to get this established cap on an actual good subprobability of prefixes. No conditioning on the aggregate halving sum, no artificial independence of complete offsets, and no union cost over exponentially many flag patterns.

An alternative without marks is Hadamard's deficiency method: for I=−log₂p(R), Z=(dL−I)_+≤dL, the atom count gives P(I>dL+u)≤2^−u, hence EZ≤dL−H(p)+1/ln2=O(δ d) by entropy continuity. Chernoff for Z/(dL)∈[0,1] then bounds sum Z by O(δ a) outside exp(−cδ t) and the same backward proposal applies. Either method yields good offset cap and uniform loss exp(−c δ^s M) when a≈M. The flag argument uses point-mass thinning rather than the entropy continuity step.

## 2. Physical uniform-box transport with variable δ

Use previous exact geometry, now uniformly for δ varying with M, provided d=o(δ M) and δ^s M→∞. Take full precision stop B=M−g, g=floor(δ M), or fractional B=floor(β M), g=M−B for any fixed 0<β<1. Let a be the largest multiple of d not exceeding B/2−δ M (positive for small δ). Reject τ≤a, τ>B/2+δ M+O(1), overshoot O>δ M/2. These have exp(−c δ² M) or exp(−c δ M) mass in the stopped renewal model, no larger than exp(−c δ^s M). For full precision g≈δM the overshoot cut ensures physical cylinders fit; for fractional g linear it is automatic. Good prefix failure exp(−cδ a/d) is exp(−c_ζ δ^s M). Extra flags can be marginalized: all statements about the retained physical seeds are subprobability thinning.

For each fixed aggregate S_a and exact suffix, target X determines unique prefix residual modulo3^a by subtract/divide/unit inversion, as in the combined audit. Every complete word supplies at most one rank at that X and rank mass ≤2^(−g+δM/2+1). Sum over at most M aggregate sums and conditional stopped suffix probabilities totaling at most one. The cap is
`ν(X)≤M·2^(−a[L−Cδ]−g+δM/2+1).`
Endpoint height is below 2^(g+(B/2+δ M)L+2). Set M'=ceil(g+(B/2+δ M)L+2). Relative to the next odd-uniform box,
`ν≤2^(C_ζ δM + O_ζ(d+ln M)) μ_(M'), ν(total)≥1−exp(−c_ζ δ^s M).`
The floor of a loses O(d) bits, included here. For full stop M'=(α+O(δ))M+O(1), M'≥αM−O(1). For fractional β, M'=(1−λβ+O(δ))M+O(1). These inequalities have uniform constants (ζ and β fixed). This is a smooth pointwise density domination, not TV mixing of the physical endpoint.

## 3. Growing number of stages, uniform error accounting

Choose tiny fixed final δ_* and c₀>0. For increasing stages δ_j define earlier values backward by δ_{j−1}=c₀ δ_j^s, ending at δ_{J−1}=δ_*. Take maximal J with δ_0≥M_0^(−κ), where κ∈(0,1/s) is fixed. Then J=ln ln M_0 / ln s+O(1), because log(1/δ) obeys an affine multiplication by s in the backward recursion. Σδ_j=O(1) uniformly. Full-stop scale recurrence gives
`α^j M_0−O(1)≤M_j≤C α^j M_0+O(1). `
In particular M_j≥M_0/polylog(M_0). Uniform b,d now satisfy
`d_j/(δ_j M_j) ≤ C M_0^(κs−1) polylog(M_0)→0.`
Thus every stage lemma applies and O(d_j+ln M_j) is absorbed by O(δ_j M_j). The accumulated density exponent before stage j is bounded by a constant times δ_(j−1) M_(j−1), since values decrease super-geometrically backwards and adjacent M ratios stay bounded. Choose c₀ sufficiently small (uniformly) so this is less than half c_ζ δ_j^s M_j (with base conversion). Each stage's loss for the previously retained law is therefore at most exp(−c' δ_j^s M_j). Throughout δ_j≥M_0^(−κ) and M_j≥ M_0/polylog(M_0), so the sum of the J errors is ≤ exp(−c'' M_0^η) for any η<1−κs. Choose κ correspondingly small.

At the end M_J≤C α^J M_0=O(M_0/(ln M_0)^γ_s), γ_s=−ln α/ln s. With arbitrarily small fixed ζ>0 this implies any prescribed γ<−log₂α. Summing dyadic shells gives the stated exceptional count: shells below sqrt X cost O(sqrt X), larger ones have ln(size) comparable to ln X and geometric total O(X). Initial even valuation splits by the odd part; for j≤.5 log₂X the same bound holds with a geometric factor, larger j cost O(sqrt X). Since output from odd part y≤n obeys the increasing asymptotic bound, this transfers to every integer start. Neither an infinite-stage iteration nor uniform convergence rate in ζ is claimed.

## 4. Quantitative functional law on fixed macroscopic horizons

Fix T<1/λ, a fractional β∈(0,1), and a finite J with (1−λβ)^J<1−λT. For j=0,...,J−1 choose δ_j=M_j^(−κ_j) with κ_i>s κ_j for i<j, κ_0<1/s. Then accumulated earlier cap exponent O(M_0^(1−κ_i)) is strictly smaller than later rejection exponent order M_0^(1−sκ_j), so every rejected mass is stretched-exponentially small. Physical stage time is Sτ=B+O(δM). Reject actual stage starts below 2^(M−δM) and deviations >δM in odd counts on every shortcut prefix through B+O(δM): under μ_M both are exp-small by dyadic uniformity and fair-tape Hoeffding, and the same domination transfer applies. Within each stage all actual values are ≥2^(M−δM−B−O(δM)), since both sign rails always have next value at least half the previous one. Consequently cumulative signed logarithmic correction to the affine drift is exponentially small there.

Concatenate the fixed J stages, whose cumulative clock divided by original M approaches (1−(1−λβ)^J)/λ>T. For κ=min κ_j and some η'>0, outside O(X exp(−c(ln X)^η')) starts, uniformly for all j≤T log₂x,
`|log₂ x_j−log₂ x+λj| + |#odd(j)−j/2| = O((ln x)^(1−κ)).`
For fixed ε∈(0,1) choose T between (1−ε)/λ and 1/λ: the first passage threshold x^ε therefore has shortcut time (1−ε)log₂x/λ+O((ln x)^(1−κ)), ordinary clock 3/2 times this plus same error. Initial even valuation can be truncated at order (ln x)^(1−κ) with exp-small failure, odd part has comparable log scale. Ordinary intermediate odd-step heights change logs by bounded constants.

For every fixed pattern length r the same result holds for occurrences of each binary w of length r, in every interval within this horizon: difference from 2^(−r)·interval length is O((ln x)^(1−κ)). Split starts modulo r into disjoint iid words, apply Hoeffding and union over polynomially many prefix pairs and finite patterns in each uniform fractional tape; pay only O(rJ) seam sites. This is local time-averaged equidistribution, not a CLT or a claim for growing pattern length at relative precision.

The growing-stage descent theorem and fixed-macroscopic functional law share the quantitative block transport, but have different stop buffers and horizons. The physical rank, aggregate-total ceiling, exact conditional proposal, and subsequent error budgets must all be retained.