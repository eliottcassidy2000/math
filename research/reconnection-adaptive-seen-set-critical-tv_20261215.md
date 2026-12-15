# The adaptive seen-set read has the full critical Gaussian TV limit

**PROVED, equal-size two-stage observer.** For q equally weighted labels and k=q−2 draws, compare iid to the symmetric Pólya urn of total initial mass A with A/q^(3/2)→a>0. Read n exact labels, n/q→α∈(0,1); each remaining report is whether its label occurred in that prefix. For the entire observed report sequence the limit is
```
TV → 2 Φ(√v / 2) − 1,
v = [α²/2 + (1−α)α²/(exp(α)−1)] / a².
```
Thus the [finite adaptive score gain](https://github.com/eliottcassidy2000/math/blob/9f0dadbd472319de937453a8236ce5d2fe983a52/research/reconnection-adaptive-seen-set-score-budget_20261215.md) also predicts the full detection gap at this scale. This is not an application of the [independent-channel TV theorem](https://github.com/eliottcassidy2000/math/blob/289812f81255f748f70b60c6ad2a510e648dccc3/research/noisy-reconnection-full-gaussian-tv-arbitrary-channel.md), since the tail partition is random and is selected from the observed prefix.

## 1. Tail reinforcement can be removed, but the prefix shift cannot

Given the exact prefix, write p for the fraction of seen labels. Under the iid null the remaining bits are iid Bernoulli(p). Under the Pólya alternative their distribution is *exactly* a two-color urn of initial total C=A+n and initial seen proportion b=(Ap+n)/(A+n). Both post-prefix weights are obtained by summing latent weights in the two bins. The tail is within O(m/C) in TV of m=k−n independent Bernoulli(b) draws, **uniformly in the prefix**. To see this, let K_j denote the seen count in the first j tail draws. The next probability is M_j=(Cb+K_j)/(C+j). Under that two-color urn,
```
E M_j = b,   Var(M_j) = j b(1−b)/[(C+1)(C+j)].
```
This follows from the beta-binomial variance, or the martingale recurrence for M_j. Bernoulli relative entropy to b is bounded by (M_j−b)²/[b(1−b)], by the chi-square bound. Sum over j<m by the entropy chain rule and use Pinsker. When b=1 both laws are identical. Therefore replacing the reinforced binary tail by this *shifted* independent tail changes the total comparison by o(1); replacing b by p would discard the signal.

## 2. Prefix and tail have independent Gaussian limits

The full-label prefix log likelihood under the null has expansion L_h = B_h/A − v_h/2 + o_P(1), where B_h is the prefix centered collision sum and v_h=α²/(2a²). For clarity, this is the [critical full-label expansion](https://github.com/eliottcassidy2000/math/blob/53c470a64fad861eb1fa5226153534c1c73cd1f4/research/reconnection-critical-gaussian-tv-unequal-blocks.md) with the sample size n instead of k: the numerator increments in its Taylor expansion are q times each past count, and denominator increments are the draw indices. The expected second-order difference is binom(n,2)(q−1); the variance is O(q^5) by replacing one draw and using bounded fourth moments for occupancies conditional on the changed labels. The cubic remainder is O_P(q^4/A³)=o_P(1). For the first-order martingale, its increment after t draws has conditional variance t(q−1)+2B_t, with fourth moment O(q^4). The centered part of the summed conditional variance has L² norm O(q^(5/2)) by summing the individual L² bounds for B_t. Thus B_h/A converges to N(0,v_h).

Under the null p→1−exp(−α) in probability, bounded away from 0 and 1 with high probability. Conditional on the prefix, expand the Bernoulli tail log likelihood from p to b. For T the count of seen reports it is
```
(b−p)(T−mp)/(p(1−p)) − m(b−p)²/(2p(1−p)) + o_P(1).
```
Here b−p=n(1−p)/(A+n)=O(q^(−1/2)); the centered quadratic error is O_P(√m(b−p)²), the cubic O_P(m|b−p|³), uniformly on a fixed compact interior range of p. The conditional characteristic function of its first term tends in probability to that of a centered normal with variance v_t=(1−α)α²/[a²(exp(α)−1)], by the binomial CLT (or Taylor expansion of its characteristic function). Since that limit is constant and the conditional characteristic functions are bounded by one, joint characteristic functions with the prefix show the two normal terms are independent.

The joint likelihood for the shifted independent-tail alternative has mean one at each q and converges under the null to exp(G−v/2), G normal with variance v=v_h+v_t. The limit also has mean one, so uniform integrability gives the stated TV by taking half the expected absolute difference from one. The tail replacement transfers it to the original adaptive experiment. At α=1/2 the variance is 0.6353735… of the full-label variance, rather than 0.25 from any scheduled binary tail. This is the equal-block marked urn, not a model of actual primes or a general adaptive-channel theorem.
