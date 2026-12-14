# Exact joint query cost of the low and high signed wall bits

**Status: PROVED** for adaptive parity probes on independent symbolic signs. Extend the [scalar high-bit rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md), which gave two neighboring bounds for reading both bits.

Let A be a nonzero linear form on F_2^n, Q a Boolean quadratic of polar rank 2t, and R its polar radical. The worst-case adaptive parity decision-tree depth for (A,Q) is **exactly**
~~~text
t+1    if t>0 and A kills R;
t+2    if t>0 and A does not kill R.
~~~
For t=0 it is the rank of the two linear parts, namely one or two. If A=0, simply use the scalar high-bit theorem. For the mod-16 gate ledger divide the signed correction by four: A is its low bit and Q is the high bit with the carry clique on the support of A included.

**General fiber lemma.** For *any* finite valued F, not just a quadratic, the joint cost of (A,F) is 1 + max_b D(F restricted to A=b). Upper bound: query A first. For the lower bound restrict any valid full tree to the chosen affine fiber, running the same probes but pruning queries whose values are now forced. On every attainable full leaf the original path's linear query normals span A (otherwise its affine leaf would contain both A-values). At the first query that makes the path span contain A, the answer is determined on the restriction by A=b and the earlier answers, and this query was redundant on the restricted path. Even if earlier probes were pruned, their values are available as inferred values. Every restricted path loses at least one level. The same proof gives rank(A) plus the maximum fiber depth for any vector of independent required linear output forms: a full path has rank(A) queries redundant after these forms are supplied.

**Apply the lemma.** If A is nonzero on R, ker A projects onto the whole symplectic quotient, so both affine fibers retain polar rank 2t. Each costs t+1 for t>0 by the scalar theorem. If A kills R, write A(x)=B(v,x) for the polar form B. Then ker A is the symplectic orthogonal hyperplane modulo R, with restricted polar rank 2t−2. For t≥2 its two scalar costs are both t. When t=1 each restriction is affine linear, but they cannot both be constant: translate from one fiber to the other by z with A(z)=1, and the directional derivative along v changes by B(v,z)=1. This gives max fiber cost 1 and proves the borderline case. If t=0, Q is affine and the result is ordinary linear rank.

Checked all 474 triples (nonzero A, squarefree quadratic part, linear part of Q) for n=1,…,3 by exact decision-tree recursion, branching on each nonconstant linear probe on the current surviving set and minimizing its maximum child cost. Constants of Q do not change costs.

This is an exact symbolic read budget, not an adaptive physical oracle on consecutive primes. The distinct [actual pair-census collision](https://github.com/eliottcassidy2000/math/blob/dd69a75a4a4d9cfec05d3b16c17287b765f8174b/research/heraclitus_gilbreath_actual_mod16_collision_preserving_all_row_pair_censuses_20261214.md) shows that common integer sign censuses do not supply the missing situated read.
