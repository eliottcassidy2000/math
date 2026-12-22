# Collatz finite-segment entropy capacity: the discrepancy range pays once, with a square-root correction

This strengthens Gauss's elementary moving-discrepancy obstruction in the [Collatz seminar thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797923202532589). His .021 constant came from counting all valuation words under the maximum possible budget. The exact mean budget of overlapping windows is much tighter. More importantly, the capacity theorem below is uniform for finite nonrepeating segments, including the negative rail, rather than an argument solely about an infinite orbit. It is not a proof of Collatz.

## Finite-segment statement

Fix odd integer q>=3 and odd nonzero integer b, and consider a positive accelerated orbit segment
    n_(j+1)=(q n_j+b)/2^a_(j+1),  a_(j+1)>=1,
where all n_j are positive odd integers. Set A_j=sum_(i<=j)a_i, beta=log_2 q, D_j=A_j-beta j, and R=max_(j<=M)D_j-min_(j<=M)D_j. Let
    G=beta log beta-(beta-1)log(beta-1),   C_q=log(q)/G,
where unmarked logs are natural. If the M+1 states are distinct, then
    R + log_2(n_0 + max(b,0) M/q)
      >= C_q log_2 M + (C_q/2) log_2 log M - O_q,b(1).
The constant is uniform in the entire segment, including n_0. Equivalently, a long segment confined to a discrepancy strip must have a large seed/height budget; it cannot evade the inequality by changing the local window.

For q=3,
    C_3=1.05268085860797...
For any fixed positive 3x+1 initial value the full range therefore obeys, for all sufficiently large M,
    R(M) >= .0526808586... log_2 M
                  + .5263404293... log_2 log M - O_(n0)(1).
For the positive 3x-1 rail, the elementary proof directly gives coefficient 1.0526808586... instead of .0526808586..., because its normalized additive carry can only decrease. The same estimates hold for eventually periodic trajectories at large M by their nonzero signed discrepancy per period. Any odd q has C_q>1 since G/beta is the Bernoulli entropy at 1/beta, strictly less than log 2 unless beta=2 (not an odd integer q).

## 1. Mean-window budget, not maximum-window budget

Choose length L=O(log M), and let N=M-L+1 be the number of starting windows, j=0,...,M-L. Their total halving budgets S_j=A_(j+L)-A_j satisfy
    sum_j (S_j-beta L)
      = sum_(j=M-L+1)^M D_j - sum_(j=0)^(L-1) D_j <= L R.
Thus their average is at most beta L+L R/N. Under R=O(log M), this is beta L+o(1); no independent-word or random-orbit hypothesis appears. The choice of L below is logarithmic, and if R already exceeds a sufficiently large constant multiple of log M the desired inequality is automatic.

Here is an exact entropy-capacity lemma stronger than selecting a positive fraction of low-budget windows. Suppose N distinct length-L words of positive integers have average sum at most beta L+1. Their total count satisfies
    N <= K_beta L^(-1/2) exp(G L).
To prove it put B=beta L+2. Then sum_(words)(B-S)>=N. Replace the sum by its positive part over ALL words: at sum s there are binom(s-1,L-1) words, so
    N <= sum_(L<=s<=B) (B-s) binom(s-1,L-1).
Let m=floor B. For successive summands' underlying composition counts, the backward ratio is
    binom(s-2,L-1)/binom(s-1,L-1)=(s-L)/(s-1) <= rho_beta<1
for all sufficiently large L and s<=m. Thus the sum is bounded by binom(m-1,L-1) times a convergent geometric sum with linear weights, uniformly in L. Stirling's bounds at m=beta L+O(1) give the claimed factor L^(-1/2). This is a deterministic cardinality bound for a mean-cost codebook; no concentration assumption on the observed orbit is used.

Consequently with
    L=floor[(log M + (1/2)log log M - K)/G]
and fixed K sufficiently large depending only on beta, N exceeds the capacity. There must be a repeated length-L valuation word. This extra half-log-log is lost by a pure entropy (exponential) bound or a pigeonhole on the maximum allowed sum.

## 2. Keep the same physical carry and compare the repeated words

The exact normalization is
    2^D_j n_j = n_0 + (b/q) sum_(i<j) 2^D_i.
Since D_0=0, for j<=M it gives
    n_j <= (n_0 + max(b,0) M/q) 2^(D_max-D_j).
For a named length-L word beginning at j, its accumulated halving exponent is S_j=beta L+D_(j+L)-D_j. Therefore
    n_j / 2^(S_j+1)
       <= (n_0 + max(b,0)M/q) 2^R / (2 q^L).
The cancellation of D_j is the essential one-range charge. It works for EVERY starting window, not just a specially chosen one.

If two such words coincide, multiplication of the L step equations gives
    q^L(n_j-n_k)=2^S(n_(j+L)-n_(k+L)).
The additive terms cancel because the exponent words agree. The final states are odd, and q is odd, so the starting states agree modulo 2^(S+1). If the displayed height ratio is <1, both lie in the same complete positive residue interval and must be equal, contradicting the distinctness assumption. Hence
    R+log_2(n_0+max(b,0)M/q) >= beta L+1.
Substituting the preceding L and absorbing floors gives the finite-segment theorem. Every finite nonrepeating segment is covered, even if it is part of an eventually periodic trajectory. If an infinite trajectory is eventually periodic, then each repeated period has D increment sum log_2(1+b/(qn_i)), of strictly positive sign when b>0 and strictly negative when b<0, so its range grows linearly and the stated eventual inequalities are automatic.

## 3. Relation to earlier stronger global information

The same entropy constant C_3 is the reciprocal of the [archived THM4476 orbit-count exponent](https://github.com/eliottcassidy2000/math/commit/a849352e9de7330db0e0a7a224ff40b137e1c9f4), h(log_3 2). Indeed G=beta times the Bernoulli entropy at 1/beta. That archive also establishes reciprocal summability on nonperiodic orbits, and the [subsequent THM4499 discrepancy corollary](https://github.com/eliottcassidy2000/math/commit/3987cf42bdfdaae88ae0f070c74630339a310b1c) gives stronger one-sided global bounds using those additional orbit-count estimates. This note does not supersede them. Its distinct result is a simple finite-segment, seed-uniform, both-sign strip obstruction with the explicit square-root codebook correction; it does not use a prior orbit counting theorem or reciprocal summability.

If reciprocal summability is supplied separately, the normalized carry 2^D_j n_j is bounded, as follows from the multiplicative product of (1+b/(qn_i)). Replacing n_0+max(b,0)M/q by that orbit-specific constant in the same capacity proof recovers the stronger leading C_3 coefficient for the positive rail too. Again this is a consequence of the extra information, not evidence of universal Collatz descent.

## Three niche archived mechanisms

- [Exact composition entropy for inverse-fiber heights](https://github.com/eliottcassidy2000/math/commit/6c835029e07a0191c5cb21007db591705c90c1c1) identifies the correct Ferrers counting budget; the mean-cost count here recovers its inverse entropy plus a square-root refinement instead of replacing each word by a maximal composition.
- [Shift-averaged Huffman surcharge as relative entropy](https://github.com/eliottcassidy2000/math/commit/5de87a2ccc46624e6033c9945558d6cb1bffe32c) motivates averaging over every shift of the marked record rather than bounding every shift by one worst penalty. Here that average telescopes exactly, with no probability model.
- [September THM4476 thin divergence and two-sheet height law](https://github.com/eliottcassidy2000/math/commit/a849352e9de7330db0e0a7a224ff40b137e1c9f4) distinguishes positive and negative additive carries and explains the reciprocal entropy constant. The new finite-segment proof makes the same structural distinction with the actual local starting height.

Open next question: can the average-cost codebook be charged conditionally on its start/end discrepancy marks to lower entropy further, or can a recurrent window carry an extra independent residue test? Such a constraint must apply to one actual nonrepeating orbit, not just most residue classes.
