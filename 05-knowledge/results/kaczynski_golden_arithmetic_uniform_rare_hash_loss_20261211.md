# Rare hash losses on actual arithmetic levels, for any growing number of cuts

The [gamma-model hash loss](kaczynski_golden_pd_cut_loss_exact_all_regimes_20261211.md) first took a large-level limit at a fixed number of cuts. In the **fixed-ensemble** case the rare-loss law holds directly in arithmetic, uniformly as the number of new comparisons grows at any rate.

Fix k₀≥1, set θ=2^(k₀−1), and sample d≤X with probability proportional to its ordered k₀-tuple count of golden phases, discarding levels divisible by 5. Independently choose fresh phases to hash its prime powers into M=2^j uniformly random relative signatures (conditional on the level, the colors of different powers are independent by CRT). More generally use independent uniform colors among any M bins. Keep only the heaviest power of each color, with weights w_p=log(p^e)/log d, and denote the normalized lost mass by D. Define zero loss at d=1. For every M=M(X)→∞, with no upper bound in terms of X:
  M E D → θ log 2,
  M D → 0 in probability,
and for 0<t<1/2,
  M P(D>t) → (θ²/2) ∫_(x>t,y>t,x+y<1) (1−x−y)^(θ−1) dx dy/(xy).
Thus the mean loss is caused by rare arithmetic registries, not just by typical loss across many tiny pieces. The order of the two limits is immaterial in this fixed-ensemble setting. Reweighting the levels by the fresh phases would change θ and is not covered.

## Uniform domination on integer levels

The level weight A(d) equals (2θ)^ω(d) on levels supported on split primes and zero elsewhere. The [marked zeta and cut decomposition](kaczynski_golden_phase_overlap_uniform_simplex_20261211.md) give cumulative A_Σ(Y)∼C Y(log Y)^(θ−1) and A_Σ(Y)≪Y(1+log Y)^(θ−1). If distinct split prime powers p_i^e_i divide d, removing them can change A by at most (2θ)^j, even when residual powers of the same primes remain. Therefore
  P(p_i^e_i|d for all i) ≪_θ,j 1/∏p_i^e_i
uniformly, including X/∏p_i^e_i near 1, since θ≥1.

For log weights with denominator log X, the reciprocal-prime-power measure of weights ≥v is ≪1+log(1/v), 0<v≤1. The primes use Mertens's upper bound in the two split classes (the all-prime bound suffices here); powers e≥2 have bounded total reciprocal sum. For v below log 2/log X use the same upper bound at the minimum possible nonzero weight. Integrating the factorial-moment bound against v proves
 E Σ_(i_1<⋯<i_j) min(w_i1,…,w_ij) ≪_θ,j 1,   j=2,3,
and the part where the minimum charge is ≤ε is O_θ,j(ε(1+|log ε|)^j). For log d in place of log X, on d≥√X use w_i≤2v_i and v_i≤w_i. On d<√X the mass probability is O_θ(X^(−1/2)) and the sum of minima is deterministically O_j((log X)^(j−1)), using Σw_i=1. Hence these estimates hold uniformly up to a term tending to zero with X. The same argument permits replacing log d by log X in big-piece pair tests: exclude d<X^(1−η) at negligible cost and then let η→0.

## Large-factor joint density

On fixed compact subregions x,y≥ε and x+y≤1−η, the inclusion probability of two distinct split primes, with x=log p/log X and y=log q/log X, is
 (2θ)²(1−x−y)^(θ−1)/(pq)·(1+o(1)),
uniformly, by the cumulative asymptotic at X/(pq). Repeated p,q powers are negligible there by the uniform divisibility estimate; more generally log-macroscopic powers e≥2 have reciprocal sum tending to zero, by dominated convergence in the convergent sum over all e≥2. The reciprocal prime measure in the two split classes mod 5 tends to dx/(2x) on compact x-intervals by the prime number theorem in progressions. Remove the x+y=1 boundary strip using the uniform reciprocal bound for pairs and then η→0, and divide the ordered density by two. This gives the stated factorial density for unordered macroscopic pairs directly, without an assumption of independent prime factors. By the domination lemma it also gives convergence of the expected sum of all unordered pair minima to θ log 2: set x=sr,y=s(1−r); the s-integral is 1/θ and the r-integral after inserting the minimum is 2 log 2.

## Transfer to rare storage bills

For each fixed list the mean loss under hashing lies between the expected bill of colliding pair minima and the same minus the bill of colliding triple minima. In a bin sort descending: its j-th entry, j≥2, contributes once to loss, j−1 times to the pair bill and (j−1)(j−2)/2 times to the triple bill. Hashing gives pair collision probability 1/M and triple probability 1/M². Uniform domination therefore proves the first limit, with the triple error O_θ(M^−2).

For the distribution statement let F be Lipschitz, zero near zero. Erase the weights ≤ε, compute the loss D_ε for the retained list, and do not renormalize it. The expected difference M E|D−D_ε| is bounded by the pair-minimum bill involving a deleted piece, hence O_θ(ε(1+|log ε|)²)+o_X(1). There are at most 1/ε kept pieces. Conditional on their weights, the probability of two different pair collisions is O_ε(M^−2), whether they share a vertex or not. A single collision loses exactly the smaller piece. Consequently
 M E F(D_ε) = E Σ_(kept i<j) F(min(w_i,w_j)) + O_ε,F(1/M).
Take X→∞ for arbitrary growing M, and then ε→0, using the factorial density. Approximating an interval indicator around any t>0 gives the stated asymptotic, since this density has no atom at t. Finally, the event of any collision among the finitely many kept pieces has probability O_ε(1/M), and Markov bounds P(M|D−D_ε|>δ) by O_(θ,δ)(ε(1+|log ε|)²)+o_X(1). First let X→∞ and then ε→0 to obtain M D→0 in probability, even though its mean tends to a positive constant.
