# Extreme IID anchor clumps have a Catalan tail

For the [linear-budget IID anchor law](https://github.com/eliottcassidy2000/math/blob/d6e249e2ced049adab0ec9c02c33e1b38240890d/research/gilbreath-iid-linear-budget-anchor-compound-poisson.md), a clump is not geometric. Its size has a square-root singularity and a power correction in its exponential tail. The correction also controls the largest clump of an actual growing finite scan in the same IID model.

Use the notation a=alpha(1-p), b=(1-alpha)p, c=(1-alpha)(1-p), d=alpha p, r=a/b, with 0<alpha<p<1. Let Delta(z)=(1-c-dz)^2-4abz and gamma(z) the smaller branch of the slack-walk quadratic. The clump PGF is equivalently
```
G(z) = (1-r) z gamma(z)/(1-r z gamma(z)).
```
This follows by substituting the quadratic into the Palm formula 1-(1-z)L(z)/theta, or by the first-deficient-window convention of the [independent walk derivation](https://github.com/eliottcassidy2000/each-problem/commit/08bff3b62440882ec38e6dee6801163fad4e665e).

## Tail of one clump

The first zero R of Delta is the unique positive solution of 1-c-dR=2 sqrt(abR). It is greater than one: at z=1, the left side is a+b>2 sqrt(ab). Explicitly
```
R = ((sqrt(ab+d(1-c))-sqrt(ab))/d)^2.
```
The other zero is real positive and strictly larger. The only possible nonzero solution of r z gamma=1 would be z=1: substitute gamma=1/(r z) into the quadratic and multiply by r z to get alpha(z-1)=0. But gamma(1)=1 on the selected branch and r<1. Thus R is the sole dominant singularity, and the denominator is nonzero even there. The quadratic gives
```
gamma(z) = gamma(R) - sqrt(-R Delta'(R))/(2aR) sqrt(1-z/R) + O(1-z/R).
```
Algebraic square-root transfer ([Flajolet and Odlyzko](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf)) yields, for clump size C,
```
P(C=m) ~ K R^(-m) m^(-3/2),
K = (1-r) sqrt(-R Delta'(R)) / (4a sqrt(pi) (1-r R gamma(R))^2).
```
In the fair-alpha-one-quarter fixture Delta(z)=(z^2-22z+25)/64, hence R=11-4 sqrt(6), about 1.202. The resulting decay rate is about 0.832, but multiplying a geometric tail by m^(-3/2) is essential. The Catalan resemblance comes from the same algebraic square root (a first-return recursion), not an identification of the counts with Catalan numbers.

## Largest clump in a single growing scan

Let q_k be the single-anchor probability, mu_k=N_k q_k, and assume mu_k → infinity but mu_k log^2(k)/k → 0. Join anchor starts when consecutive starts differ by at most L_k, with L_k the integer ceiling of A log k for a sufficiently large fixed A. Let M_k be the largest number of anchors in one such clump. Uniformly over all integers h>=0,
```
P(M_k <= h) = exp(-mu_k theta P(C>h)) + o(1).
```
This is not an interchange of the fixed-mean limit with a growing mean. Here is a quantitative trimming and coupling argument.

1. In the notation of the compound-Poisson proof, use independent retained blocks of B=k^2 starts separated by k+1 excluded starts. With probability 1-o(1) no discarded anchor occurs, since the discarded expected count is O(mu_k/k+B q_k). Also, with probability 1-o(1) no retained block has an anchor pair separated by more than L_k: the union bound from the uniform exponential overlap and independence beyond length k gives O(mu_k exp(-c_0 L_k)+mu_k B q_k). Thus every nonempty block is one clump, and different blocks cannot be joined at this radius.
2. Conditional on an anchor, the first L_k future steps couple to the limiting slack walk in total variation with error O(log^2(k)/k). For starting slack s<=L_k, the binomial downward ratios differ from r by O((s+1)/k), so their products, and the resulting probabilities after normalization, differ by total O(L_k^2/k); both tails past L_k are geometrically small. With that slack fixed, the L_k outgoing sites sample the conditioned population without replacement. Coupling sampling with and without replacement costs at most L_k(L_k-1)/(2k); changing the with-replacement parameter from (E-s)/k to alpha costs O(L_k(L_k+1)/k). Incoming bits are already exact. The probability of additional anchors beyond the cutoff in the limiting walk is exponentially small: split according to the initial geometric slack and the binomial deviations in the independent outgoing and incoming counts, exactly as in the finite overlap bound.
3. If a block has at least h+1 anchors, exactly one of them has precisely h later anchors in that block. Conditional on each anchor away from the rightmost L_k sites, the count of its later anchors agrees in distribution with the limiting future count J up to O(log^2(k)/k+B q_k), by the coupling and the uniform finite overlap tail. The last L_k sites cost O(L_k/B) in the conditional average. It follows uniformly in h that a block exceeds h with probability B q_k [P(J=h)+O(log^2(k)/k + B q_k)]. The Palm identity is P(J=h)=theta P(C>h). Multiplying the independent block void probabilities, the total error tends to zero by assumption; the quadratic log error is O(mu_k B q_k).

Consequently for h → infinity in the critical integer range the limiting exponent uses P(C>h) ~ K R^(-h) h^(-3/2)/(R-1). In particular,
```
M_k = log_R mu_k - (3/2) log_R(log_R mu_k) + O_P(1).
```
The uniform integer formula preserves the lattice effect instead of claiming an unqualified continuous Gumbel limit. This is a fixed-depth IID scan only; it does not provide an arithmetic exclusion or a growing-depth prime-gap estimate.
