# Dependent endpoint labels separate the two dyadic Gilbreath cooling laws even with fair marginals

Extend the [iid endpoint-run model](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md). The endpoint mask is still iid of density q, and a non-endpoint lies strictly between 0 and H. In each maximal endpoint run, attach an independent stationary binary Markov chain with strictly positive transition matrix P and stationary row π. A label 0 is endpoint 0; a label 1 is endpoint H. This is a control model, not a hypothesis about consecutive primes.

Define c_j to be the collision probability of two independent stationary words of length j, with c_0=1. Let M_ij=P_ij², and let v_i=π_i². Then c_j=v M^(j−1) 1 for j≥1. Put
```
    R = (1−q) v (I−q M)^(-1) 1.
```
If n q^(t+1) tends to s>0, the two no-ceiling probabilities converge to
```
    t=2^k:     exp(−(1−q)s [1−R])
    t=2^k−1:   exp(−(1−q)s [1−(1−q+qR)/2]).
```
They agree **only** for an iid fair label chain. In all other cases the depth immediately before a power of two has the higher limiting ceiling probability in the matched scaling. The split occurs even if every label is marginally fair.

## Proof

A ceiling cell must have a full endpoint interval beneath it. On that interval the scaled fold becomes XOR, as in the iid model. A long complete run with J outputs has J geometrically distributed on the positive integers with parameter 1−q, conditional on being long enough. Fix J first. At t=2^k, Pascal reads are endpoint XORs with separation t. The two fixed-length labeled endpoint blocks become independent by Markov mixing, so the conditional safe probability tends to c_J.

At t=2^k−1, the first output is the parity of the initial full window. Consecutive outputs differ by the XOR of the departing and arriving labels. The J−1 increments all vanish precisely when these two short endpoint blocks agree. They are asymptotically independent, giving limiting probability c_(J−1). Conditional on both short blocks, the initial full-window parity is asymptotically fair uniformly in their labels: in the untouched part of the Markov bridge, condition additionally on all sites except a set of nonadjacent interior sites. Those sites become independent given their neighbors. Strict positivity of P bounds each conditional signed mean in absolute value by one fixed number less than 1. Taking their product bounds the parity bias exponentially in the untouched length. Thus the conditional safe probability tends to c_(J−1)/2. Truncate J and then sum its geometric law to get R and (1−q+qR)/2. The ordinary renewal sandwich applies to the independently labeled complete runs; an incomplete last run has chance at most q^(t+1) of mattering. The rate of complete runs per input site is 1−q, giving the exponential laws.

For every j, Cauchy–Schwarz gives c_j≥2^(-j), with equality exactly for the uniform word distribution. Hence R≥(1−q)/(2−q), which is precisely the condition R≥(1−q+qR)/2. Equality forces both the one- and two-letter distributions to be uniform and therefore the chain to be iid fair. This proves the strict direction for all other strictly positive chains, not just biased stationary marginals.

## Explicit fair-marginal example

For the symmetric chain with flip probability a, write r=a²+(1−a)². Then c_j=r^(j−1)/2, so R=(1−q)/(2(1−qr)). At q=2/3 and a=1/4, R=2/7 and the preceding-depth run-safe value is 11/42. The resulting exponents are 5s/21 and 31s/126, in place of the iid-fair s/4. Thus the Pascal carry distinguishes correlation that the one-site balance cannot detect.
