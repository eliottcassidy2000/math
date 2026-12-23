# Symmetric quadratic parity waves on a named binary fiber

Standalone mathematics inspired by the wave setup in [note 207](https://github.com/anthropics/crypto-notes/tree/main/notes/000207-mod-three-correlation-bound). Scope: the symmetric quadratic on a uniform Hamming-parity fiber, not the source's general correlation problem or any security claim.

Let X be uniform over {0,1}^n conditional on wt(X)=b mod 2, n>=2. Write Q(X)=binom(wt(X),2) mod 2, z=exp(2πi/3), and let a be a binary vector of weight s. Set u=(2−sqrt(3))/4, v=(2+sqrt(3))/4. Then

|E[(-1)^(Q(X)+a·X) z^wt(X)]|²
= u^(n−s)v^s + u^s v^(n−s) + 1[n even] 2(uv)^(n/2)(−1)^(b+n/2−s).

The maximum among all a is attained at s=0 or n, and is exactly
u^n+v^n+1[n even] 2(uv)^(n/2)(−1)^(b+n/2).

Proof: on the parity fiber (-1)^Q=i^(wt−b). Put t=iz, A_s=((1+t)/2)^(n−s)((1−t)/2)^s. The conditional expectation is i^(−b)(A_s+(-1)^b A_(n−s)), by inserting the parity projector. The two factors have squared magnitudes u and v, and their ratio is purely imaginary. Multiplication yields the stated squared magnitude. The sum of the first two terms is convex in s, symmetric under s↔n−s. When n is odd the cross term vanishes. For even n, the best interior candidate is at s=1 or n−1 (the cross term is constant within each parity class). Even the worst endpoint beats the best such candidate: the base-term gap is (v−u)(v^(n−1)−u^(n−1)), which exceeds 4(uv)^(n/2). Indeed, division by (uv)^(n/2) makes the gap a positive increasing function of even n, and at n=2 the gap is 3/4>1/4. Strict convexity gives uniqueness of the maximizing weights. Thus the limiting exponential rate is sqrt(v)=cos(π/12), rather than the linear-only sqrt(3)/2. For n>=3 the symmetric quadratic beats every linear-only character: the quadratic endpoint norm is at least v^(n/2)−u^(n/2); the linear-only norm is at most (3/4)^(n/2)+(1/4)^(n/2), by the same parity projection and convexity. The strict inequality holds at n=3 and division by v^(n/2) makes each competing ratio decrease.

Verification: enumerated every binary x for each n=2..15, both b, every representative s=0..n; 266 comparisons, maximum squared floating discrepancy 4.47e−14.

Structural bridges:
- [Mod-four signed triangle fibers](https://github.com/eliottcassidy2000/math/commit/66cedfb78a4c29a4061a49a7a2f932bcee8ac6a4): the quadratic is the second binary digit of total weight, not an independent sign.
- [Petersen cut-cycle parity](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md): conditioning on a named parity is the sum of two reflected character amplitudes, not an absolute-value average.
- [Krawtchouk valuation-separated carry sensors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/krawtchouk-valuation-separated-carry-sensors.md): weight-indexed character degeneracy separates exact phases from aggregate counts.
- [Coupled two-parity distribution](https://github.com/eliottcassidy2000/math/commit/2e862274a8aacfdd319e7bd6f46dcd804558f9d7): retaining the named parity introduces an interference term even when the unconditioned magnitudes coincide.
