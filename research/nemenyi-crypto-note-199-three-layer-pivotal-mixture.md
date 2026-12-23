# Exact pivotal-count distribution of three-layer read-once formulas

2026-12-23. Circular pass 18/223. Source [note 199](https://github.com/anthropics/crypto-notes/tree/main/notes/000199-ajtai-linial-optimal), README's mathematical nations-of-tribes formula and influence example only. This is independent reliability/sensitivity arithmetic for a Boolean function under fair independent inputs; no coin-flipping strategy or protocol claim.

Let F be an AND of h blocks, each an OR of b disjoint clauses, each an AND of t bits. Define K(X) as the number of bit positions whose individual toggle changes the output on a uniform random input X. Put p=2^-t, q=1-p, z=q^b, a=b p q^(b-1), and w=t p/q. Then the exact probability generating function is

E s^K = [(1-z-a)+a s^t]^h
          + h z(1-z)^(h-1) (1-w+w s)^b
          + 1-(1-z)^h-h z(1-z)^(h-1).

Proof: a block succeeds if at least one clause succeeds. If all h blocks succeed, a bit is pivotal iff it belongs to the sole successful clause of its block. A block has exactly one success with mass a, >=2 with mass 1-z-a, giving the first term by independence. If exactly one block fails, pivotal bits are precisely the one missing bit of every clause in that failed block containing exactly one zero. Conditional on no successful clause there, clauses are independent and each has exactly one zero with probability t p/q=w. This produces the second term. If two or more blocks fail, changing one bit cannot repair the formula; K=0, giving the final constant. The distinction between the two nonzero-output branches is exact.

Differentiation at s=1 gives E K=2 h a t (1-z)^(h-1); the two nontrivial contributions are equal since z b w = a t. The full distribution is not inferred from that mean.

## A sharp sparse-failure limit
Let h→∞, t→∞, and choose b so that h q^b→λ∈(0,∞). Then b p/log h→1, h a/log h→λ, and
K/(t log h) converges in distribution to a three-atom mixture:
- value λ, mass e^-λ (all blocks succeed);
- value 1, mass λ e^-λ (exactly one fails);
- value 0, mass 1-(1+λ)e^-λ (two or more fail).

Indeed the number of failed blocks is Bin(h,z) tending to Poisson(λ). Given none fail, K/t is Bin(h,a/(1-z)), whose mean is asymptotic to λ log h and relative variance tends to zero. Given exactly one failure, K is Bin(b,w), with mean asymptotic to t log h and relative variance tending to zero. No other cases contribute. Conditional convergence and the limiting branch probabilities prove the stated mixture; when λ=1 the first two atoms merge.

For a balanced limiting Boolean formula, P(F=1)→1/2, so λ=ln2. The law of the normalized pivotal count has masses 1/2 at ln2, ln2/2 at 1, and (1−ln2)/2 at zero. In particular the influence scale does not concentrate at its mean ln2 (from the exact derivative). Big influence is composed of separate reliability modes rather than one universal local geometry.

## Three archive joins
- [Petersen missing topological bit](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md): a single damaged block retains its own correction channels.
- [September Pólya fairness frontier](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/amm12592_procgen_20260923_uniform_frontier.md): balance of a scalar output does not imply concentration of its internal state.
- [Tournament marked excursion mixing](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/marked-matching-longer-excursion-collision-and-mixing-scale.md): keep named conditional branches before averaging.
This complements Fermat's read-once finite certificate allocation and Hardy's pinned triangle parity restrictions, but addresses only independent random reliability inputs, not a protocol or its robustness.
