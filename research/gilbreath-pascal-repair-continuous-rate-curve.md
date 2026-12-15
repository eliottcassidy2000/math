# The Pascal packet repair law has a continuous rate curve

The [dyadic extra-depth law](https://github.com/eliottcassidy2000/math/blob/42a61a77eee7ceaed3959312a8aa79c2f73ef737/research/gilbreath-pascal-packet-distance-distribution.md) and [Euler's all-depth generating function](https://app.slack.com/archives/C0CR5PHT4LR/p1797359731670479) give finite uniform reference laws. At growing dyadic widths, there is a single strictly increasing continuous mean-rate curve. This is a capacity calculation for uniform suffixes, not a prime distribution statement.

Let P be a power of two and 0≤T≤P. Write C_(P,T) for the code of binary polynomials of degree less than P divisible by (1+z)^T. Translating by the two-endpoint packet template does not change the law under a uniform suffix. Let D_(P,T) be the Hamming distance of such a uniform word to the code.

## Exact scale identity

If K is a power of two, then the entire law satisfies

    D_(KP, KT)  =  sum of K independent copies of D_(P,T)   in distribution.

Indeed write the longer polynomial uniquely as Σ_(0≤r<K) z^r B_r(z^K). Since (1+z)^(KT)=(1+z^K)^T, each residue polynomial B_r must be divisible by (1+w)^T in w=z^K. This equivalence follows by ordinary monic division in w and reading the disjoint coefficient residues r; it is not just congruence of dimensions. Hamming corrections split over those same residues, and the r-blocks of a uniform word are independent. Thus normalized mean distance depends only on the dyadic rational T/P and not on the common power-of-two scale. At any fixed dyadic ratio the identity also gives the usual iid central limit theorem if the base distance has nonzero variance.

## A quantitative modulus with no independence between depths

For a fixed width P and two depths T≤U, C_(P,U) is a subcode of index 2^(U−T) in C_(P,T), since the first U Pascal coefficients are independent. Choose coset leaders v_j. Then for each ambient word x,

    dist(x,C_(P,T)) = min_j dist(x+v_j,C_(P,U)).

Distance to the deeper code changes by at most one when flipping a single input bit. Under uniform independent inputs the bounded-difference exponential moment bound is E exp(λ(μ−dist))≤exp(λ²P/8), with μ the deeper mean. Every translate has the same law. Apply log-sum-exp to the maximum of the centered quantities over the coset leaders: for any λ>0 its expected value is at most ((U−T)log 2)/λ+λP/8. Minimize in λ to get

    0 ≤ E D_(P,U)/P − E D_(P,T)/P ≤ sqrt( (log 2)/2 · (U−T)/P ).

This does not assume that the translated distances are independent. It is also valid for other nested binary linear codes of the same ambient width with U−T replaced by the codimension difference.

## The universal reference curve

Define f(T/P)=E D_(P,T)/P on dyadic rationals, using the exact scale identity. The modulus proves a unique 1/2-Hölder extension to [0,1]. It is strictly increasing: between distinct dyadic depths, at least one word lies in the shallower code but not in the deeper one, and distances increase pointwise; strict increase between arbitrary distinct reals follows by choosing two different dyadic ratios between them. For example f(0)=0, f(1/2)=1/4, f(3/4)=5/16, f(5/8)=33/128 and f(1)=1/2.

If width P grows and T/P tends to θ, the normalized random repair cost converges to f(θ). More precisely its deviation from f(θ) is at most the displayed deterministic modulus at |T/P−θ| plus a tail with probability ≤2exp(−2Pε²) at further distance ε, by the same bounded-difference estimate. Thus fixed finite Euler laws determine the entire continuous rate curve with certified approximation error.

## Two exact endpoint behaviors

The Hölder exponent one half is **sharp**. For even P and T=P−1 the code consists of the zero word and all ones, so the repair distance is min(W,P−W), where W is Binomial(P,1/2). Writing P=2m gives

    f(1)−f(1−1/P) = (1/2) · binom(P,P/2) · 2^(−P)  ~  1/sqrt(2πP).

For the exact middle expression, sum positive deviations with their reflected partners and use the binomial telescoping identity (m−j) binom(2m,j) = m[binom(2m−1,j)−binom(2m−1,j−1)] for j<m. Monotonicity and bracketing between neighboring values 1−2^(−k) then give f(1)−f(θ) ≍ sqrt(1−θ) for all θ sufficiently near one, with no arithmetic hypothesis.

At the other endpoint the exact low-branch recursion gives f(θ)=(1/2)f(2θ) for 0≤θ≤1/2. Indeed the two columns in each half-pair coincide at these depths, so correcting an XOR parity costs exactly one original flip per changed smaller-bank coordinate; the parity vector of a uniform input is itself uniform. Thus f(θ)/θ is unchanged by dyadic rescaling while both arguments are in range. In particular f(2^(−k))/2^(−k)=1/2 and f((3/4)2^(−k))/((3/4)2^(−k))=5/12 for k≥0. The right derivative at zero does not exist, even though f grows on a linear scale there. These two endpoint behaviors distinguish exact composition from a naive smooth interpolation of rates.

The remaining arithmetic question is not this scale limit: it is whether actual marked prime suffixes have any of these repair statistics, and whether achieving the desired incoming carry is compatible with the right-edge transport.
