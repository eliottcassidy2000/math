# A population of split banks: a lower counting exponent and a bounded expected charge defect

Let U be the normalized finite split-Witt Euler product on g≥6 named rational projective nodes, as in the [logarithmic residual law](https://github.com/eliottcassidy2000/math/blob/898b330fe8e9e2c25872016456baca883aa5d27b/research/frobenius-witt-residual-properness-stable-depth-height.md). Write N_g(t) for the number of labeled configurations modulo PGL₂(Q) with U≥t. For each ε>0,

$$
N_g(t)\gg_{g,\varepsilon}t^{-6/(g-3)+\varepsilon}.
$$

In particular the six-node counting exponent has lower bound 2 and [upper bound 4](https://github.com/eliottcassidy2000/math/blob/3bf846bd66cc6979e84616d655bae7f16f369a44/research/hardy-split-witt-anchor-average-count.md). The lower bound comes from a positive proportion of full-dimensional rational boxes, not a one-parameter degeneration. In those boxes the exact leading charge is (g−3)² log H /3.

## A pair-determinant ledger and its exact slack

Use primitive integral homogeneous vectors v_i and put Dpair=Σ_(i<j) log |det(v_i,v_j)|. Work at each prime in the chart rooted at the Gauss vertex: the reductions modulo p^k of the projective points form nested partitions. A pair valuation counts levels at which its two names are in the same class. A length l class C of size h therefore contributes binom(h,2)l to the local pair ledger. The same class contributes γ(h)l to the charged Witt depth E; whole-bank and singleton-complement edges have zero charge. Let γ₂=(g−3)/(3(g−1)). Direct substitution gives the exact per-depth slack

    γ₂ binom(h,2) − γ(h) = h(h−3)/6 + 1_(3 does not divide h)/3.

This is zero at h=1,2,3 and strictly positive for h≥4. Consequently E≤γ₂ Dpair. This proof includes charts with marks at infinity: coalescence is equality of primitive projective vector classes modulo p^k, equivalently vanishing of their determinant there.

## A thick rational box

Fix three named points at 0,1,∞. For each of the m=g−3 other names, choose a primitive vector (a_i,b_i), with b_i∈[H/2,H] and slope a_i/b_i in a fixed closed subinterval of (0,1). Choose the m subintervals disjoint and separated from one another and from 0,1. Each name has ≍_g H² available pairs (elementary Möbius inversion in a fixed planar sector). Every choice gives a distinct ordered moduli point, since the three fixed names remove all projective freedom. Between two moving names the determinant is ≍_g H²; between a moving name and an anchor it is ≍_g H; anchor-anchor determinants are units. Thus, uniformly in these boxes,

    Dpair = [m(m−1)+3m] log H + O_g(1),
    γ₂ Dpair = (g−3)²/3 · log H + O_g(1).

The upper bound on E, together with the logarithmic residual law, already implies the counting lower bound. For example all these boxes have U≥H^(−(g−3)²/3−o(1)); take H a suitable power of 1/t and count ≍_g H^(2m) configurations.

## Bounded expected defect

In fact E is within O_g(1) of the displayed leading charge on a positive proportion of the boxes. Select each primitive pair uniformly and independently in its sector. For any fixed primitive projective residue modulo p^k, a randomly selected moving name hits it with probability O_g(p^(−k)+H^(−1)): one coordinate of the residue is a unit, so one row of a linear congruence determines the other coordinate modulo p^k once the first is selected. There are O(H(H/p^k+1)) integer candidates, and the sector has ≍_g H² primitive candidates before this restriction. The bound is also uniform when the chosen residue is a previously sampled moving name.

A class of size at least four contains some quadruple. Two anchors cannot be in that class since each pair has unit determinant. With one anchor, three independent names must hit its residue; with zero anchors, condition on the first moving name and the other three must hit the same residue. The probability for either kind of quadruple is O_g((p^(−k)+H^(−1))³). No class of four can occur for p^k≫H², since all nonzero pair determinants are O_g(H²). The expected total weighted depth of all classes of size at least four is therefore

    O_g(Σ_(p^k≪H²) log p · (p^(−k)+H^(−1))³) = O_g(1).

For the first cubic summand use the convergent sum of log p/p^(3k); for the second there are at most O_g(H²) distinct prime powers, each with log p=O_g(log H), giving O_g(H^(−1)log H). The elementary inequality (x+y)³≤4(x³+y³) absorbs mixed terms. Every slack factor above is bounded solely by g, and there are only a fixed number of possible quadruples. Markov's inequality then gives a positive proportion with additive slack O_g(1). For that subpopulation the residual satisfies

    log U = −(g−3)²/3 · log H + O_g(log H / log log H)

for large H. Thus the pair determinant ledger predicts the leading exponent for many rational configurations, although higher collisions can invalidate that prediction in specially engineered families. This neither identifies the true global counting exponent nor supplies general arithmetic gluing.
