# In the biased parallel ring, the chance of extinction depends on the time phase

Use [Littlewood's parallel-ring model](https://github.com/eliottcassidy2000/math/blob/97a5b5a978a350cdd6e9a4920efc6b700040b3a3/research/littlewood-gilbreath-parallel-ring-hot-cluster-clock.md), T(x)_j=|x_j−x_(j−1)| on a cyclic ring. Initially P(1)=p, q=1−p, and P(2|even)=theta with 0<theta<1. Put u=2theta(1−theta). At times t→∞ with n q^t→s∈(0,infinity), the probability that the whole ring is binary has different limits at t=2^r and t=2^r−1:
```
    t=2^r:     exp(−s p q · u/(p+q u))
    t=2^r−1:   exp(−s p q · (1−p/[2(p+q u)])).
```
For uniform ternary heights the constants agree, as expected. For biased even heights the second phase has strictly more live runs. This is stronger than the phase dependence of the [anchored biased cluster weight](https://github.com/eliottcassidy2000/math/blob/5815427bd82965446bc3b798658ea68c6ec7bb4d/research/gilbreath-cap-two-biased-hot-clusters-2adic-window.md): here even the probability of *any* heat changes.

## Marked run calculation

On an even entrance run of length t+J, each eligible final mark is the corresponding length-(t+1) stencil of (1+S)^t on the initial independent Bernoulli-theta marks. This is the adjacent-XOR recurrence on the surviving even interval. For a candidate run beginning with t+1 evens, J has law p q^(J−1); the intensity of candidate starts is s p q. The Poisson separation argument of the fair case applies unchanged once the conditional cluster law is known, because eligibility depends only on the parity word, long J tails are geometric, and disjoint entrance runs have independent marks given parity.

At t=2^r, the stencil is just its two endpoints. For each fixed J and all large r, the J pairs are disjoint, so the final marks are iid Bernoulli-u. In particular the probability of all zero is (1−u)^J. Averaging in J gives p(1−u)/(p+q u), and the live probability is u/(p+q u).

At t=2^r−1 every coefficient in the stencil is 1. Consecutive output bits differ by the two bits that enter or leave the window. For fixed J and large r these J−1 edge pairs are disjoint, so the successive toggles are iid Bernoulli-u. The first output bit is asymptotically fair and independent of the toggles: condition on all the finitely many edge bits and its remaining common middle is the parity of t−O(J) unrelated Bernoulli-theta bits, whose bias goes to zero. Thus the limiting all-zero probability is (1/2)(1−u)^(J−1). Averaging gives p/[2(p+q u)]. The difference of the two live probabilities is p(1/2−u)/(p+q u)>0 when theta≠1/2. The geometric tail lets fixed-J convergence pass to these averages.

For example p=1/3 and theta=1/4, at the same s the Poisson hot-run intensities are s/7 and 10s/63, respectively (first 9s/63). Neither synthetic model takes prime gaps as independent, nor does the result assert anything about a center column of another automaton.
