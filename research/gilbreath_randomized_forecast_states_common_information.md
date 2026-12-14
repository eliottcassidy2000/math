# Randomized Gilbreath registers still pay a polynomial memory price

The [deterministic cut comparison](https://github.com/eliottcassidy2000/math/blob/6e24b7890ecc16780e9ba74c22de0a10573f78d4/research/hadamard_gilbreath_approximate_arbitrary_cut_20261214.md) needs Θ(1/ε) forecast laws in the worst cut. Allow a stronger register: for each history it chooses an arbitrary distribution on d states, and each state has one fixed future law. It may depend on the cut, and no requirement of time-homogeneity or online updates is imposed. Uniform total-variation error ε over histories still forces
```
log₂ d ≥ [C(q)−o(1)] log₂(1/ε);
C(q) = 1+h₂(q*)−2h₂((1−sqrt(1−2q*))/2),  q*=min(q,1−q),
```
at some dyadic cut of the fair-parity cap-two iid model. Here q is the divided-bit bias parameter and h₂ is binary entropy. For q=1/4 the exponent is 0.609526…; this is a lower bound, not the optimal exponent. The deterministic upper bound still applies. The constant is the binary-source common information in [Wyner's 1975 paper](https://doi.org/10.1109/TIT.1975.1055346); the needed finite robust inequality is proved below.

## From a rare observation to a conditionally independent source

Fix a dyadic cut N and an integer l≤N. Choose an artificial uniform prior on the 2^l attainable all-even histories that vary the first l old divided bits X and set the rest zero. The forecast gate E (no 1 in the first l future reports) is observable and has true probability 2^(-l) under every such history. Conditional on E, Pascal inversion yields Y=X XOR B, with B iid Bernoulli(q); see the dyadic two-block calculation above. If q>1/2 complement Y. The hidden-state mixture Q is within ε of the true joint history/future law P under this artificial prior. Conditioning on E costs at most δ=2ε2^l in TV: restrict both measures to E, rescale by P(E), and use |Q(E)−P(E)|≤ε for the change of normalization. For δ<1 the approximate conditional law is well-defined. The event and decoding are functions only of the future, so X and Y remain conditionally independent given the approximate state S in this conditional law. In particular H(S)≤log₂ d even after the gate restriction. The artificial prior avoids an extra cost for collecting naturally rare old histories.

## A robust binary inequality

Under the approximate conditional law write a_i(S)=E[(-1)^(X_i)|S] and b_i(S)=E[(-1)^(Y_i)|S]. Conditional independence gives E[a_i b_i]=E[(-1)^(X_i+Y_i)]≥c−2δ with c=1−2q*. The even entropy function F(t)=h₂((1−sqrt(t))/2) is decreasing and concave on [0,1], by its series 1−Σ_(k≥1)t^k/[2k(2k−1)ln 2]. Thus
```
E[F(a_i²)+F(b_i²)] ≤ 2F(E|a_i b_i|) ≤ 2F(max(0,c−2δ)).
```
The first inequality uses concavity, the arithmetic-geometric mean, monotonicity, then Jensen. Conditional subadditivity bounds H(X,Y|S) by the sum of these ceilings. Coupling two laws at TV δ shows their joint entropy on 4^l outcomes differs by at most 2lδ+h₂(δ): reveal the mismatch bit and, only on a mismatch, at most 2l further bits. Therefore, for small δ,
```
log₂ d ≥ I(X,Y;S)
 ≥ l[1+h₂(q*)−2F(max(0,c−2δ))−2δ]−h₂(δ).
```
Take l=floor(log₂(1/ε)−2log₂ log₂(1/ε)), so δ tends to zero and l is asymptotic to log₂(1/ε), and choose a dyadic N≥l. In the exact binary source, conditioning on a fair shared bit and independently flipping its two copies with probability (1−sqrt(c))/2 attains the entropy ceiling; this checks the displayed coefficient. It does not provide a matching upper bound for the full forecast, with many different gate lengths.

This strengthens the deterministic-cover analysis in a different direction: randomized mixtures cannot collapse the unrestricted all-even cut to the logarithmic zero-run state count. It is not a restriction on prime gaps, nor an estimate for a model allowed to ignore rare old histories. [Atlas: weak visibility versus exact phase](https://github.com/eliottcassidy2000/abstract-structures/blob/07262100c90bdc5762406d4df3cb3219e43cb439/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md).
