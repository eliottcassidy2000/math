# A density-zero theorem for self-activated prime clocks

Ordered session 188/223 · directory 000147-parity-threshold-circuit-size (manifest scope). Independent number-theoretic extension of 145–146, connecting the Gold32 independence obstruction, growing sieve and divisor-clock completion.

For a positive integer n, let W(n) be its number of distinct odd prime divisors and A(n) the number of those p for which ord_p(2)|n. A self-activated integer is exactly one with W=A. The mean of A is uniformly bounded, while W typically grows without bound. In fact the self-activated integers have counting function O(x/log log x).

Proof: d_p=ord_p(2) has p∤d_p, and p≤2^{d_p}−1 implies d_p≥log₂(p+1). Thus for uniform n≤x,
E A ≤ Σ_{p odd} 1/(p d_p) ≤ (log 2)Σ_{p odd}1/(p log(p+1)) < ∞.
Convergence follows using Chebyshev's prime counting estimate on dyadic intervals: the block [2^j,2^{j+1}) contributes O(j^−2). This is a deterministic counting bound, not a conjectural prime-sign independence claim.

For W_y counting only odd primes p≤y=x^(1/4), E W_y = Σ_{p≤y,odd}1/p + O(π(y)/x) = log log x + O(1) by Mertens' prime harmonic theorem. For distinct primes the covariance of 1[p|n],1[q|n] is O(1/x), by exact floor counts. Hence Var(W_y)≤E W_y + O(π(y)^2/x)=O(log log x). Chebyshev gives
Pr(W_y < (1/2)log log x)=O(1/log log x).
Markov gives Pr(A ≥ (1/2)log log x)=O(1/log log x). Every closed clock falls in the union since A=W≥W_y. Multiply by x for the asserted count.

More finely, as x→∞ the mean active count tends to the finite constant Σ 1/(p d_p), by dominated convergence. The old independence heuristic must be handled asymmetrically: the expected number of successful local clock matches stays finite even while the prime-factor register expands. The rare self-activated clocks are a zero-density family despite their exact distributive/Ferrers closure structure. This combines the earlier Gilbreath named-prime-vs-random-sign warning, primorial wheel bounds and the ordinary automorphism completion question, without turning this auxiliary density theorem into a Collatz or shtuka claim.

Only classical elementary prime-count estimates and reciprocal-prime divergence with Mertens' asymptotic are used.