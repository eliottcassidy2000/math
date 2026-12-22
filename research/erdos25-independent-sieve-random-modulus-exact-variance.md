# Erdős #25: exact random-modulus covariance and sharp sublinear variance

2026-12-22. Extends [Heraclitus's independent prime variance calculation](https://github.com/eliottcassidy2000/math/blob/59e44556d5fa8b86d9496e8eb0a82ea2d460301c/research/heraclitus-erdos25-sparse-prime-window-variance-conductors.md) from length averages to a positive, exact pointwise formula, including pairwise coprime composite moduli. This is a restricted independent-sieve result, not the general Erdős #25 density theorem.

Take distinct pairwise coprime moduli q_i>=2, delete one residue per modulus, with finite activation threshold at least q_i; assume sum 1/q_i<infinity. Let f be the surviving indicator, δ=prod(1-1/q_i), and V(H) the natural-start mean square of the centered H-window count, as in the linked note. For each i independently include q_i with probability w_i=1/(q_i-1)^2. Put Q equal to the product of the included moduli (empty product 1). The random product is almost surely finite, including the deterministic inclusion of q_i=2 when present.

**Theorem.** With r_Q(H)=H mod Q in [0,Q),

    V(H)=δ² E[r_Q(H)(Q-r_Q(H))].

More generally the entire centered covariance kernel is

    Cov(f(x),f(x+t)) = δ² [E(Q * 1[Q divides t]) - 1].

Thus the window covariance is the exact positive mixture of single-residue modular clock covariances, rather than just a Fourier conductor sum. This applies to every H, and is independent of the choices of forbidden residues.

## 1. One local covariance and a CRT product

For one modulus q, the joint survivor probability at separation t is (q-1)/q when q|t, and (q-2)/q otherwise, since either one or two residues are forbidden in the common residue coordinate. Normalize by ((q-1)/q)^2. The result is exactly

    (1-w)+w q*1[q|t],  w=1/(q-1)^2.

CRT makes these factors independent in Haar start averages. Multiplying them is the expectation of Q*1[Q|t] by pairwise coprimality of the included moduli. Since E Q=prod(1+w_i(q_i-1))=δ^-1, all these quantities are finite.

For an infinite sieve, natural-start covariance equals the Haar covariance by a tail union bound. A modulus active at x or x+t with x<=X has q_i<=X+|t|; among those sites it has at most (X+|t|)/q_i+1<=2(X+|t|)/q_i hits. The omitted tail has vanishing upper density as the cutoff grows. The same reasoning applies simultaneously to any finite window. Consequently the infinite limit is legitimate also for delayed starts and composite coprime moduli.

For fixed Q, write H=aQ+r. The number of ordered pairs i,j in {1,...,H} congruent modulo Q is r(a+1)^2+(Q-r)a², by the residue occupancy counts. Multiplying by Q and subtracting H² gives r(Q-r). Sum the covariance over all ordered i,j to prove the formula.

For k finite moduli, average uniformly over lengths modulo their product. For each random Q this gives (Q²-1)/6. Then E Q²=prod(1+w_i(q_i²-1))=2^k/δ, recovering δ²(E Q²-1)/6=(2^kδ-δ²)/6. This independently rederives Heraclitus's result without cotangent sums and shows it works with composite coprime moduli.

## 2. Universal strict sublinearity

For every such fixed sieve, V(H)=o(H) as H tends to infinity. For each finite Q, r(Q-r)/H tends to zero; uniformly it is bounded by Q because r<=H. Since E Q=δ^-1 is finite, dominated convergence proves the result. In particular every high-density independent sieve has less than linear count variance, even those with arbitrarily quiet lengths and unbounded Cesàro variance.

For the finite or infinite model with no modulus 2, let W=prod(1-w_i)>0. For H sufficiently large to exceed zero, retaining just singleton random subsets with q_i>2H gives

    V(H) >= (δ² W /2) H sum_(q_i>2H) 1/q_i,

because r=H, Q-r>Q/2 and w_i q_i>=1/q_i. The contribution of a singleton is an exact positive summand. This demonstrates why an averaged variance statement cannot give a uniform power-saving estimate.

## 3. Sharpness against every proposed sublinear rate

Given any function B(H)>0 with B(H)/H ->0, and any desired density loss η>0, there is a prime set with sum 1/p<η and δ>=1-η such that V(H)/B(H) is unbounded along a sequence H_j. We may insist no prime 2.

Choose ε>0 small, 2ε<η. Inductively choose H_j beyond all primes of the previous finite block, with B(H_j)/H_j<=2^-2j. Start the next block beyond max(2H_j, 2^j/ε); divergence of the sum of prime reciprocals lets us pick a finite block of primes with reciprocal mass between ε 2^-j and 2ε 2^-j, since the last added prime has reciprocal at most ε 2^-j. All blocks are distinct. The sum of reciprocals is at most 2ε, so the claimed density follows by product lower bound; W is positive. The singleton estimate at H_j gives

    V(H_j)/B(H_j) >= (δ² W/2) ε 2^j -> infinity.

Thus o(H) is the correct qualitative universal upper bound among these independent positive-density sieves, but there is no uniform replacement rate B=o(H), even for densities arbitrarily close to one. This is about worst-case families, not a single fixed sieve defeating every rate.

## Three archived mechanisms

* [August LRC zero-mode divisor ancestry](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/07-reflections/lrc-zero-mode-cochain-divisor-ancestry-and-boolean-realization-codex-20260815.md) retains the actual divisor pullback instead of an unmarked sheet count. Here the random subset's product Q is precisely the full divisor coordinate.
* [October pinned discrepancy/reset residual tails](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md) distinguishes the original source weights from a fresh independent law. Here (and only here) CRT derives the exact independence, so the covariance factor is justified instead of assumed.
* [S107 two-clock carry CRT charts](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session107_quasirandom_arithmetic_20261029/orders/ORDERS_CARRIES_AND_CRT.md) warns that uniform local marginals do not automatically give a joint law. The shared separation t is retained through the condition Q|t, which is what makes the mixture exact.

The independence hypothesis remains essential; intersecting moduli in arbitrary first-kill envelopes do not supply this product. No claim of unrestricted #25 solution.
