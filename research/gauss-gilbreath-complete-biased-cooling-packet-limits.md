# Complete subsequential packet laws for biased Gilbreath cooling

The [iid endpoint-run model](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md) and [fixed dyadic deficit law](https://github.com/eliottcassidy2000/math/blob/543bafe04b349aaeb44d88dce065bd6281776310/research/littlewood-gilbreath-biased-cooling-dyadic-deficits.md) extend to **arbitrary depth subsequences**. A finite packet either washes out to fair bits, is a Pascal transform of independent biased bits, or starts with a finite fair register and then has independent biased Pascal differences. The rule is determined by the 2-adic depth limit and one high-bit statistic. This is an iid control for a fixed public arithmetic model, not a claim about prime gaps.

Let t tend to infinity and pass to a subsequence with 2-adic limit τ. On an iid Bernoulli-p endpoint run, let Z be J consecutive depth-t Pascal outputs for fixed J, with 0<p<1. Put a=1−2p and let h_m=(1−a^(2^m))/2, interpreting m=∞ as h∞=1/2.

- **τ is the ordinary nonnegative integer d.** Choose B=2^b>d+J, write t=B H+d eventually, and pass to a subsequence where s₂(H)→m in the extended nonnegative integers. The packet converges to the depth-d Pascal transform of iid Bernoulli h_m bits. In fact for any sufficiently late t with s₂(H)=m<∞, the law on the J named outputs is already exact.
- **τ is the ordinary negative integer −d, d≥1.** Choose B=2^b>max(d,J) and write t=B H+B−d eventually. Set v=ν₂(H+1), the initial run length of ones in H. Pass to a subsequence where m=s₂(H)−v converges in the extended nonnegative integers. If m<∞, the first min(d,J) output bits are independent fair; if J>d, they are independent of the J−d forward order-d Pascal differences, which are iid Bernoulli h_(m+1). If m=∞ all outputs are independent fair. Here v tends to infinity by 2-adic convergence; the statistic m does not depend on the sufficiently large fixed choice of b, since dropping more low bits eventually removes only some of these trailing ones.
- **τ has infinitely many zeros and ones in its 2-adic digits.** All J outputs converge to independent fair bits.

These cases cover every subsequential packet limit: compactness in the 2-adic integers gives τ, and the remaining nonnegative integer statistic has a further convergent subsequence in the extended integers. Requiring one fixed J is not restrictive: choosing the same depth sequence works for all fixed J by the formulas.

## The two-block moment

Use X as a formal variable over F₂. For a nonzero probe polynomial P of degree <J, the signed XOR moment is a raised to the coefficient weight of (1+X)^t P. At fixed B>J and t=B H+l, with 0≤l<B, write

    (1+X)^l P = L + X^B R,       deg L, deg R < B.

The high block polynomial W(Y)=(1+Y)^H has popcount M=2^s₂(H). If W has C consecutive runs of ones, over the pairs of coefficients of W and YW there are C positions of each type 10 and 01, and M−C positions of type 11. Consequently the exact exponent, not just an asymptotic, is

    C (wt L + wt R) + (M−C) wt(L+R).

The run count is C=2^(s₂(H)−ν₂(H+1)): all low v digits of H are ones, so for each allowed choice of high digits the low v digits make one full interval of 2^v consecutive indices. The next digit is zero, leaving at least one equally long gap between these intervals. This identity also makes the exact finite biased packet law computable without scanning the full row.

For τ=d≥0, R=0 by B>d+J, so the exponent is M wt((1+X)^d P). This is the characteristic function of the claimed biased Pascal packet. For τ=−d, L=R iff (1+X)^B divides L+X^B R, equivalently (1+X)^d divides P. Indeed X^B+1=(1+X)^B and L+R has degree <B. When equal, L=R=P/(1+X)^d. When unequal, M−C=C(2^v−1) tends to infinity. The surviving Fourier moments are therefore exactly those of independent Bernoulli h_(m+1) order-d differences and an independent fair initial register, because the first d coordinate probes represent all possible remainders modulo (1+X)^d. If m goes to infinity all nontrivial moments vanish. For the last case choose B so that B−l≥J, possible because τ has infinitely many zero digits. Then L+R cannot vanish for a nonzero P by the same divisibility test. Both M→∞ (there are infinitely many fixed one digits higher than b) and the displayed exponent is at least M: the first term is at least C and the last at least M−C. All nontrivial moments vanish.

## Cooling consequences

Let q be the probability of an endpoint, independent of its label, and suppose n q^(t+1)→s. If Z_J is the limiting packet, its hot-run probability averaged over the geometric packet is

    H_* = 1 − Σ_(J≥1) (1−q) q^(J−1) P(Z_J is identically zero),

and the no-ceiling probability tends to exp(−(1−q)s H_*), by the same independent-renewal argument as in Euclid's note. The geometric tail makes passage from each fixed J to the sum valid. For a negative-depth limit and finite m, Littlewood's explicit two-geometric-sum formula holds with h=h_(m+1). For example t=3·2^k−1 has the same one-bit fair initial register as t=2^k−1, but its difference probability is (1−a^4)/2 instead of (1−a²)/2. On the positive side, t=3·2^k+d gives an exact finite-window depth-d transform of independent h₂ bits. Hence depth modulo every fixed power of two by itself does not determine cooling.

Three archival mechanisms: the [dyadic cooling ancestry gate](https://github.com/eliottcassidy2000/math/blob/c2ce0d59e63dbc1f5dc16960154522464d8b441f/research/hardy_gilbreath_dyadic_cooling_max_apex_divisibility_20261214.md) localizes high values to endpoint intervals; [Pascal upper-box erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/5261aef225115e7b58dda4752ef4aee0ac50dacf/abstract-concepts/odd-prime-pascal-erasure-upper-box-footprint.md) emphasize the named digitwise support rather than total row size; the [marked witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) separates the exact retained coordinates from a noisy statistic. Here W and its shift contribute separate 10, 01, and 11 supports.
