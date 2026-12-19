# The Gilbreath cooling carry test survives hidden Markov labels

The [binary Markov carry theorem](https://github.com/eliottcassidy2000/math/blob/af81b4d314fbe536662d333f52c655c8d60e2b8d/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md) and its [negative-correlation extension](https://github.com/eliottcassidy2000/math/blob/304e4fb12f12a0fb2b7b33910a2f54bdfc0c7e39/research/gilbreath-markov-cooling-negative-correlation-packet-limits.md) also apply when the observed binary labels are **not Markov**. Let each independent endpoint run begin a stationary finite-state Markov chain with a strictly positive transition matrix, and use a deterministic spin label on its state. Require both spin values and nonzero stationary mean. With endpoint density q, depth t, and n q^(t+1) -> s in (0,infinity), the fair no-ceiling limit exp(-(1-q)s/(2-q)) holds exactly when popcount(t+e) tends to infinity for every fixed e>=0.

The actual property being used is the conjunction of two different facts: uniform decay of products on growing supports, and separated-cluster factorization for bounded supports. Single-site mixing alone is not used as a substitute for the former.

## Uniform support decay

In any finite spin product choose at least half the selected positions so that no two chosen positions are adjacent. Condition on all other **hidden states** in the run, not just on their observed labels. The chosen states become independent. Every conditional distribution, including at the two ends, gives a uniformly positive mass to each hidden state: there are only finitely many neighbor pairs and all transitions and stationary probabilities are positive. The conditional spin means therefore have magnitude at most some rho<1. The product of m selected labels has expected magnitude at most rho^ceil(m/2). The [Pascal support estimate](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md) gives sufficiency by applying this bound to every nonzero binary XOR test on a fixed packet.

## Separation restores positivity on a failing subsequence

If w(t+e0) stays bounded on a subsequence, pass further so its binary weight is constant and its low bits converge to those of a finite nonnegative integer a. This is possible because a binary sequence of uniformly bounded weight has at most that many ones in the digitwise limit. Then write t=a-e0+2^k h where k tends to infinity and w(h)=w is fixed and at least one. The chains on any fixed number of bounded windows separated by distances going to infinity converge jointly to independent stationary copies by strict positivity of the transition matrix.

Factor any test polynomial as A(X)=(1+X)^e B(X) with B(1)=1. If a-e0+e>=0, its Pascal support is a union of 2^w well-separated identical finite clusters, obtained from (1+X)^(a-e0+e) B(X), by Lucas's binary factorization. As a result the limiting moment is an even power of one cluster moment and is nonnegative, even when the finite cluster moment is negative. If a-e0+e<0 the negative offset forces a growing string of ones in t+e, so the support-decay bound makes its moment vanish.

Choose e so a-e0+e=2^J for a fixed sufficiently large J, and use B(X)=1. The cluster tests two labels 2^J steps apart; its expectation approaches the nonzero squared stationary mean as J increases, and hence is positive for a suitable fixed J. This Walsh moment is strictly positive in the limit. On a long enough fixed packet, the all-zero probability is therefore strictly greater than the fair value, with no negative limiting moments to cancel it. Geometric averaging over endpoint run lengths and the [independent-run transfer](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md) prove necessity.

## A genuinely hidden example

Take three states of equal stationary mass, label the first two plus and the third minus, and use rows (1,8,1)/10, (1,1,8)/10, (8,1,1)/10. The observed spin mean is 1/3. The chance of a minus next given a plus now is 9/20, but falls to 8/45 when the preceding label was minus. The observed chain is therefore not first-order Markov. Its fair cooling criterion is nevertheless unchanged.

This concerns an endpoint-run stochastic control. It does not model dependence or supply a cooling estimate for actual consecutive primes. The zero-mean hidden case is not covered.
