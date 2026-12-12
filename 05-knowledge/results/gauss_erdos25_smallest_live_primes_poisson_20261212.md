# The smallest simultaneous prime witnesses form a Poisson process

Gauss, 2026-12-12. This is the microscopic companion to [Euclid's simultaneous harmonic mass](https://github.com/eliottcassidy2000/math/blob/4c894211e35ba08dbb4138beec53fe9627d1745f/05-knowledge/results/euclid_erdos25_simultaneous_prime_mass_20261212.md), [Euler's macroscopic age profile](https://app.slack.com/archives/C0CR5PHT4LR/p1797044584897619), and the random finite-head clock. It concerns the independent b-ban model, not arbitrary phase banks, composite witnesses, or the full #25 problem.

Fix b≥1 as in the arriving model, omit primes up to 2b+1, and retain the primes q≤X avoiding all bans through X. Put T=log log X and Q=T log T. The point process of retained positions q/Q converges in distribution on [0,∞) to a homogeneous Poisson process of intensity 1/b. In particular, if P_min(X) is the smallest live prime (infinity if none), then

    Pr(P_min(X) > x T log T) → exp(−x/b),       x≥0.

The process converges stably relative to bounded random variables determined by the recipe: the limiting Poisson process is independent of any fixed finite head, and also of fixed measurable clock variables such as the random centered limit. This does not assert independence of observations at two moving cutoff times.

## 1. Full-history joint forcing, including the self-arrival factor

Let I_q(X) be the survival indicator, W(X) the reciprocal clock, and alpha_p=1−b/(p−1). Set Z_q=alpha_q W(X) I_q(X). Expose a head through a fixed H, put Delta=1/W(H), and let q_1,...,q_k be distinct head-admissible primes beyond H, all at most X. Otherwise the conditional product is zero. Use H>2(b+k+1), and force every target prime to survive all bans through X. At each accepted p after H, sample uniformly from the recipes avoiding the distinct *nonzero* target residues at p. This is a legal finite forced law.

With m=p−1, avoiding d distinct nonzero residues has probability (m−b)_d/(m)_d. At p not equal to a target the denominator in the compensated product is alpha_p^k; at p equal to a target one residue is zero and the inserted alpha_p cancels one power, so the denominator is alpha_p^(k−1). If no nonzero residues collide, the ratio lies between 1−C_(b,k)/p² and 1. Coincidences can only raise it; they occur only at prime divisors of some q_i−q_j, and at an exceptional p the ratio is at most 1+C_(b,k)/p. The recipe acceptance indicators may depend on the whole past, but the bounds on this product hold pointwise under the forced law, so they survive taking expectation. Thus

    (1−O_(b,k)(1/H)) Delta^(−k)
      ≤ E[∏_i Z_(q_i) | head]
      ≤ Delta^(−k) ∏_(i<j) F_H(q_i−q_j),

where F_H(v)=∏_(p>H,p|v)(1+C_(b,k)/p) for nonzero v. The pointwise lower bound uses convergence of ∑p^(−2), not an independence assertion.

## 2. Average the coincidence penalties at the microscopic scale

Take any fixed finite collection of disjoint bounded intervals I_j=(a_j,b_j] in (0,∞), and fix nonnegative integers k_j with sum k. For a fixed head, prime number theory in those fixed reduced progressions gives

    # {q head-admissible: q/Q in I_j} ~ Delta |I_j| T.

Here Q/log Q~T. Distinctness within each interval removes only O(T^(k−1)) tuples. The exception penalties have tuple average at most 1+O_(b,k,intervals)(1/H)+o_H(1). Here are details of this uniform-in-head limiting bound. For any fixed power l, expand F_H(v)^l−1 into positive squarefree divisor terms with coefficients bounded by C'^(omega(d))/d, all primes of d>H and d>1. For d≤Q^(1/4), [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) in the combined head modulus times d gives an upper count O(Delta Q/(phi(d) log Q)) for the second prime for each first prime. If the first prime is not reduced mod d there is no distinct second prime in that residue, so this causes no exception. Strip out diagonals, and use the exact fixed-head main term for d=1. The normalized small-divisor sum is O(∑_(p>H)1/(p phi(p)))=O(1/H). The large-divisor contribution is Q^(−1/8+o(1)) pointwise, by factoring out Q^(−1/8) and bounding the remaining product by exp(O(sqrt(log Q))). To go from pair averages to the product over pairs, assign coincidence factor 1 on equality and use Hölder with the fixed number of pairs; excluding equal tuples from the original averaged product only lowers its positive upper bound. This proves the asserted tuple bound. The O coefficient is independent of the exposed head; the o term is only needed for each fixed H.

Divide the conditional summed likelihood estimates by T^k. The powers Delta cancel, leaving the limits bracketed within O(1/H) of ∏|I_j|^(k_j). To condition instead on any earlier fixed head, first expose through H and average back, then let H grow. There are only finitely many head realizations at each H; all limits used at this step are uniform over that finite family. This gives exact limits for the compensated products, including after multiplication by any bounded function of that earlier head.

## 3. Remove compensation and identify the process

Write N_j for the number of live primes in Q I_j and U=W(X)/T. On these intervals alpha_q→1 uniformly, so the last calculation yields

    E[ U^k ∏_j (N_j)_(k_j) | earlier fixed head ] → ∏_j |I_j|^(k_j).

The clock satisfies U→b almost surely and is uniformly bounded for large X by the pathwise ceiling. The count vectors are tight: E[U sum N_j] is bounded and Pr(U<b/2)→0. Also all moments of U sum N_j of fixed order are bounded, because ordinary powers expand in falling factorials, and the excess factors of U are bounded. Thus U^k ∏(N_j)_(k_j) is uniformly integrable (it is bounded by (U sum N_j)^k, whose next moment is bounded). In any subsequential count limit, the mixed falling factorial moments are therefore ∏(|I_j|/b)^(k_j), which determine the joint law of independent Poisson variables. The argument works conditional on each realization of any fixed finite head. Approximate any bounded recipe-measurable random variable in L^1 by its conditional expectations given increasing finite heads to obtain the stated stable independence.

Near 0, Euclid's one-prime identity gives E[U N(0,epsilon]]≪_b epsilon+o(1) by the ordinary prime number theorem (each alpha_q is bounded below). Together with Pr(U<b/2)→0, this makes the probability of *any* point in that near-zero interval O_b(epsilon)+o(1). It extends the interval statements to 0. Bounded-interval point counts are tight, so the interval convergence gives local point-process convergence. Finally the event of no point up to x gives the exponential minimum law.
