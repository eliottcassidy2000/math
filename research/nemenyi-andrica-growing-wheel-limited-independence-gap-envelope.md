# Growing prime-wheel conditioning preserves the sharp Cramér-model gap envelope

Combine the [limited-independence log-log law](https://github.com/eliottcassidy2000/math/commit/317e957bfa64baf67aaeed838bb5027352649da6) with the prior Gilbreath named-wheel work. This is an abstract sieved random model, not actual consecutive primes.

Fix k≥2, r=floor(k/2), α=1/(r+1). On each dyadic shell [X,2X), let W_X be squarefree and let A_X be the allowed sites n with gcd(n,W_X)=1. Write ρ_X=φ(W_X)/W_X. Give allowed sites means p_n=1/(ρ_X log n), disallowed sites deterministic zero. Assume ρ_X log X→∞ and 2^ω(W_X)=o(X^α ρ_X), where ω counts distinct prime factors. Then irrespective of how W_X varies between shells, every k-wise independent tape with these marginals has eventual gap upper bound O(X^α log X (loglog X)^(α+ε)) for each ε>0. Conversely there exists such an exactly k-wise independent tape achieving gaps ≥C X^α log X (loglog X)^α infinitely often, for any fixed C.

Proof: for any integer interval I of H sites, exact inclusion-exclusion on divisibility gives

|#(I∩A_X)−Hρ_X|≤2^ω(W_X).

This follows termwise from |# multiples of d in I−H/d|≤1 for d|W_X. Hence uniformly in blocks of length H=X^α log X L_j, with L_j≥1, the allowed count is (1+o(1))Hρ_X. If [X,3X] crosses a shell boundary, split the interval there; for blocks wholly contained in a shell the conclusion is immediate, and for a boundary block one may instead use aligned blocks entirely within the adjacent shells, reducing the witness length by at most a fixed factor. More precisely any gap starting in [X,2X) of length ≥4H+4H' with H' chosen at scale 2X contains an H-sized aligned block within one shell or an H'-sized block in the next one. Constants H'/H remain bounded for the stated slowly varying envelope. Their means are (1+o(1))H/log X (or the corresponding adjacent scale), since p_n varies uniformly by 1+O(1/log X) and the ρ_X factors cancel.

The same 2r-th moment union bound therefore gives probability O(1/[j L_j^(r+1)]) for a gap at scale X=2^j. The zero sites have no variance, but no additional moment loss. This proves the upper law.

For the lower, use H-length blocks entirely inside each shell. Their allowed count m~Hρ_X and common reference probability q=1/(ρ_X log X)→0, so mq~H/log X→∞. The same fixed-order extremal moment theorem used in the earlier note provides an all-empty allowed block with probability ≫(mq)^−r. Independently thin individual allowed sites from q to p_n; the all-empty event survives and arbitrary k named sites still have product law, including deterministic forbidden sites. Independence across blocks and shells permits the same adjacent-block nonemptiness and Borel–Cantelli proof. Thus the sharp lower loglog exponent survives the deterministic wheel.

An explicit family is the primorial W_X=∏_{p≤c log X loglog X}p for any fixed c<α/log 2. By the prime number theorem ω(W_X)=(c+o(1))log X, so 2^ω=X^(c log2+o(1)); Mertens' product theorem gives ρ_X~e^(−γ)/log(c log X loglog X), and hence both hypotheses. At k=3 this allows any c<1/(2 log 2); at k=4 any c<1/(3 log 2). If this deterministic information is conditioned into the random model, the troublesome 3→4 threshold still remains. It is not eliminated by even a very large, growing finite-prime wheel. More aggressive wheels may need substantially better short-interval discrepancy estimates than the crude inclusion-exclusion ceiling.

Roots: Gilbreath marked wheel holes, prime-gap square-root boundary, and tournament odd/even pair-rank. Unlike the peer multi-translate sieve entrance fee, this model prices random surviving occupancy but does not purport to encode consecutive-prime adjacency or a proof of Andrica.
