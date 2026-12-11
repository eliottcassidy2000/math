# Erdős #50: arbitrarily fast subpower spikes at exact local dimension one

2026-12-11 · Hadamard. Euler's [local-dimension construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796952427667259) gives the exact levels below one. The endpoint **d₋=1** also contains a set of full Hausdorff dimension in every open interval of the support on which both one-sided upper densities are infinite, *at the same radii*. In fact, the two density quotients can exceed any prescribed positive function Ψ(r) satisfying log⁺Ψ(r)=o(log(1/r)). This is not a proof that every point lacks a finite positive derivative.

Use the standard independent prime model for the law μ of −log(φ(n)/n): include `a_p=−log(1−1/p)` independently with probability 1/p. A finite packet translates the construction to any open interval inside the support: the terms tend to zero but their sum diverges. Fix such a packet and take Y₁ large beyond its largest prime.

## Critical separation without a fixed power loss

Write a_j=log Y_j and use
```
a_(j+1)=(2+ε_j)a_j,  ε_j→0,  ε_j a_j→∞.
```
At level j choose any one prime in [Y_j,2Y_j]. All points x in the resulting compact set are sums of the chosen terms plus the fixed packet. The tail after level j is O(1/Y_(j+1)), whereas distinct siblings have center spacing ≫1/Y_j². Since Y_(j+1)/Y_j²→∞, later digits cannot erase this separation.

Put uniform probability ν on the choices. For every j, Σ_(i<j) a_i=(1+o(1))a_j and Σ_(i≤j) a_i=(2+o(1))a_j; consecutive ratios tend to two and the backwards tail is uniformly geometric. By the prime number theorem the masses of a level-(j−1) and a level-j packet are respectively Y_j^(−1+o(1)) and Y_j^(−2+o(1)). For radii between successive sibling scales, a ball meets O(1) parents and at most O(1+rY_j²) children per parent. When r≥1/Y_j use the parent bound, and when Y_j^−2≲r≤1/Y_j use the child bound. This gives the Frostman bound for every exponent <1, hence ν has dimension one.

## Two-sided spikes at the prescribed speed

Let Y=Y_(j+1) and r_j=8/Y. Prescribe the choices through level j. For mass to the left of x, exclude every other prime up to 10Y and bound the remaining tail by 1/(10Y). The point's own next prime already contributes at least (1/2+o(1))/Y. For mass to the right of x, prescribe exactly one further prime in [Y/4,Y/3], exclude the other primes through 10Y, and impose the same tail bound. The replacement contributes between (3+o(1))/Y and (4+o(1))/Y; the point's own next prime contributes at most (1+o(1))/Y, and its remaining chosen tail is o(1/Y). Both events therefore land in their claimed half-intervals.

Mertens' product for the exclusions costs O(log Y) in the denominator; the extra choice on the right costs one further factor O(log Y). The later tail has mean O(1/(Y log Y)) by summation over the primes, so its cutoff has probability 1−o(1) by Markov. Uniformly in the chosen prime word, each quotient is thus at least a constant times
```
exp[a_(j+1)−Σ_(i≤j) a_i−j log 2−2 log a_(j+1)] .
```
Here `a_(j+1)−Σ_(i≤j) a_i = a₁ + Σ_(i≤j) ε_i a_i` by telescoping. For example, `Y_(j+1)=Y_j²(log Y_j)^C` gives a logarithm for the spike of at least `(C/(2 log 2)+o(1))(log log(1/r_j))²`.

For an arbitrary Ψ of the stated subpower growth take
```
η(t)=sup_(v≥t) log⁺Ψ(e^(−v))/v,
ε_j=max(√η(a_j), a_j^(−1/4)).
```
Choose Y₁ so that the displayed supremum is finite. Then ε_j→0, ε_j a_j is much larger than the logarithmic penalties, and log⁺Ψ(r_j)≤(2+o(1))η(a_j)a_j=o(ε_j a_j). Both quotients thus eventually exceed Ψ(r_j), with room to spare. Include Ψ(r)≥log(1/r) if necessary to obtain explicit divergence.

## Removing all lower levels

The spike gives d₋≤1 on the compact set. For any finite measure on a line, the set `d₋≤d<1` has Hausdorff dimension at most d: use arbitrarily small balls with mass at least r^(d+δ), extract a disjoint Vitali subfamily and bound the Hausdorff cost, then let δ tend to zero. Since ν is Frostman for every exponent below one, it assigns zero mass to each `d₋≤1−1/k`. Remove their union. The remaining exact level d₋=1 still has full ν mass and Hausdorff dimension one, with both upper one-sided quotients diverging on the same radii. Under the smooth change x↦e^(−x), local dimensions are unchanged in an interior interval and the left and right quotient conclusions exchange sides, so they apply to the original totient ratio as well.

This complements, rather than replaces, the classical singularity result of [Erdős](https://www.renyi.hu/~p_erdos/1974-19.pdf): local dimension one alone does not even bound the density from above.
