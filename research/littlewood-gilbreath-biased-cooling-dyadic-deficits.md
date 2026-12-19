# Every fixed deficit below a dyadic depth has its own biased cooling law

Extend the [biased endpoint-run calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md). In its iid model let q be the chance of being at an endpoint, p the chance of the upper endpoint given an endpoint, and h=2p(1−p). At depths t=2^k−d for any fixed integer d≥1, put

    S_d = (1−q)/(2−q) · (1−(q/2)^d)
          + (1−q)(q/2)^d (1−h)/(1−q(1−h)).

If n q^(t+1)→s, the probability of no ceiling in the full row tends to **exp(−(1−q)s(1−S_d))**. For biased endpoints (p≠1/2, 0<p<1), these are distinct for all d≥1: the safe-run correction to the fair limit shrinks by exactly q/2 per extra deficit. Deficit d=1 recovers the preceding-depth law. This is an iid control, not a claim about consecutive primes.

## A finite-output Pascal calculation

Condition on a run long enough to have J valid outputs. Its bits are iid Bernoulli p. For a test polynomial A of degree <J over F₂, the signed moment of the selected output XOR is

    (1−2p)^wt((1+X)^t A(X)),

where wt counts nonzero coefficients. Fix a power B=2^b>max(J,d) and put t=2^k−d. Decompose the low polynomial (1+X)^(B−d)A as L(X)+X^B R(X), both of degree <B. The rest is (1+X^B)^(2^(k−b)−1), whose coefficients are all ones over the whole block. The product therefore has first block L, last block R and 2^(k−b)−1 intermediate blocks L+R. Its weight is

    wt L + wt R + (2^(k−b)−1) wt(L+R).

If L≠R the signed moment tends to zero. If L=R, then (1+X)^B divides the low polynomial, equivalently (1+X)^d divides A. In that case L=R=A/(1+X)^d and the weight is exactly twice the weight of that quotient.

These Fourier moments identify the limiting output packet. If J≤d, all J outputs are independent fair bits. If J>d, the first d output bits are fair and independent of the J−d forward Pascal differences of order d, which are independent Bernoulli h. Indeed those differences correspond to tests divisible by (1+X)^d, and complement them by the first d output coordinates; a nonzero selection among the first d produces a nonzero remainder on division by (1+X)^d. This change of variables is triangular and invertible. Hence the probability of an all-zero packet tends to

    2^(−min(J,d)) (1−h)^max(J−d,0).

Conditioned on a geometrically long endpoint run the law of J is geometric with probabilities (1−q)q^(J−1). Averaging the all-zero formula over J gives S_d by two geometric sums. The same deterministic-count sandwich as in the linked renewal proof now gives the stated no-ceiling limit.

The same calculation explains an opposite-sided control: at t=2^k+d, the two shifted copies of (1+X)^d are disjoint on every fixed output window once 2^k>J+d. Its output packet is exactly the depth-d Pascal transform of an iid Bernoulli-h packet, not the fair-initial-register model on the deficit side. This uses only the shared fixed-input linear Pascal panel.
