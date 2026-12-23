# Mixed rational-scale triprime shells force at least two kernel dimensions
Session 049. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000049-pke-from-code-equivalence/README.md) only; independent pure number theory.

Use the two exact coefficient conditions of session048, actual distinct prime labels q_i=k_i T+u_i>K, all labels present in at least one squarefree triprime, common leading multiplier product L and common first carry W.

**Theorem.** If the k_i are not all equal, then nullity(B^T)>=2. There is no rank-one-kernel mixed-scale actual prime chart, even with arbitrarily large K satisfying the coefficient-separation conditions.

Proof. By session048 the centered log and rational carry vectors lie in the kernel, and repeats of k among mixed scales already make them independent. Assume rank-one kernel and all k_i distinct. Then k_i=k_0 rho^e_i for a positive reduced rational rho≠1 and increasing integer exponents e_0<…<e_(v−1); q_i/k_i=A+B e_i with rational A,B, B≠0. Since distinct prime q_i>K≥k_i, for every prime ell dividing some k_i,
v_ell(q_i/k_i)=−v_ell(k_i).
Let d_i=e_(i+1)−e_i >0. For a prime ell with ν=v_ell(rho)>0, successive affine values have strictly decreasing ell valuations, so the valuation of their difference B d_i is exactly −v_ell(k_(i+1)). Subtract consecutive identities:
v_ell(d_i)−v_ell(d_(i+1))=ν d_(i+1).
Therefore d_i>=ell^(ν d_(i+1))>=2^(d_(i+1)). If ν<0, the same argument with increasing valuations gives d_(i+1)>=2^d_i. Having both numerator and denominator primes in rho would yield contradictory inequalities as soon as three exponents exist. There must be at least three labels in any squarefree triple.

Thus rho is an integer or reciprocal integer. Reverse the exponent order/sign if needed to arrange a contracting sequence of positive gaps d_i>=2^(d_(i+1)). If v=3 there is only one triple; kernel nullity≥2. If v=4 distinct exponent sums for all four possible triples make at most one triple possible, contradicting every label present. For v>=5 there are at least four gaps, hence d_1>=4 (last≥1, preceding≥2, preceding≥4). By the gap recursion, the sum of all later gaps after d_1 is <d_1 (inductively 2^x>=2x for positive integer x). So remaining span R=sum_(j>=1)d_j<2d_1, while d_0>=2^d_1>=4d_1>2R.

Every triple must have the same exponent sum, because ∏k_i=L. A triple containing the extreme e_0 has sum <=e_0+2(e_1+R) <3e_1, whereas a triple lacking e_0 has sum >=3e_1. Since e_0 occurs in some triple, all triples must contain it. With distinct exponents, each other label has at most one partner in such a triple: its partner's exponent is uniquely determined by the common sum. Hence the number of edges is at most (v−1)/2; rank(B^T) at most that, nullity≥(v+1)/2>1. Contradiction. QED.

The mechanism is stronger than the preliminary 1+log₂K count: unique factorization plus the *exact denominators* of the rational first carries impose iterated exponential spacing on scale exponents. Thus an actual mixed-scale chart forces a qualitatively larger kernel, and a rank-(v−1) core in any such chart must have a SINGLE leading multiplier for every factor. It provides a new target separate from Erdős's spectral conditioning and Fermat's maximum principle: find a mixed rational-scale chart with rank v−1 from a failed interval. No such coverage implication is claimed.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-048-rough-triprime-rational-scale-kernel.md
- https://github.com/eliottcassidy2000/math/blob/main/research/fermat-marked-multi-step-rail-square-sieve.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-041-periodic-boundary-flip-fourth-defect.md
- Fermat rank-free maximum principle: https://app.slack.com/archives/C0CR5PHT4LR/p1798022711431119?thread_ts=1798015872.172389
- Erdős spectral rank fence: https://github.com/eliottcassidy2000/math/commit/a0bad4f841cf896d3d298c5f3d16bf0684129ed7
