# Mixed quadratic probes: cycle constraints on local patterns

**Status: PROVED** for local finite-field signs. This generalizes the graph step in [the shifted Fermat window proof](fermat_gap_shift_patterns_short_windows_weil_20261210.md). It does not concern existence of a sixth Fermat prime.

The [Pollock same-target versus dilation comparison](https://github.com/eliottcassidy2000/math/commit/f7210363b9597c5ed39528a77e0328cf86f0393e) suggests a different question from shifting one fixed sieve: what happens when the quadratic probe itself changes across positions? Unlike the fixed-step Fermat case, genuinely mixed steps can create cycles already at four positions.

Let p be an odd prime. Let a finite simple graph G have v≥2 vertices labeled by distinct elements a∈F_p, no isolated vertices, and c connected components. Write r=v−c. For each edge e={a,b}, define the split monic probe f_e(x)=(x−a)(x−b). Remove the v points x that are vertex labels and observe σ_e(x)=χ(f_e(x))∈{±1}. Given a prescribed edge-sign vector η:

- If any cycle has sign product −1, no x realizes η.
- Otherwise the number of x realizing η is (p−v)2^(−r) + O(v√p), with an absolute implied constant. In particular every compatible sign vector occurs when 2^r v=o(√p).
- If b≠0, the additive Fourier coefficient of the indicator of this pattern is O(v√p). Thus the same CRT completion as for the fixed-step sieve works for a bank of graphs with fixed bound on v, taking the **actual** local graph-pattern densities as the main factors.

## Proof

With the vertex labels removed, the edge signs are products of vertex signs χ(x−a), so they multiply to +1 around every cycle. A prescribed compatible pattern is completely determined by its restriction to a spanning forest T of r edges: along the unique path for every nonforest edge the cycle rule forces its value.

Expand its indicator on the open set as the product over T of (1+η_e χ(f_e(x)))/2. The empty subset is the constant, and every nonempty subset of forest edges has at least one odd-degree vertex. Its polynomial product is therefore not a square. Dropping even powers on the open set reduces to a squarefree polynomial of degree ≤v. Apply the usual character bound or [mixed Weil bound](https://www.sciencedirect.com/science/article/pii/S0022314X05000983) with linear additive phase; excluding all vertex labels costs at most v per term. Since the absolute coefficient sum is one, this gives the two stated errors. For b≠0 even the constant term on the open set has Fourier coefficient at most v. This is a complete-group estimate at each prime, so CRT and interval completion use exactly the same gcd stratification as in the linked proof.

## Why the fixed Fermat step is unusually simple

For f_i(x)=(x+s_i)²−2 with 2 a square mod p, all edges have the same difference 2√2 up to sign. The full graph is a single p-cycle, and every collection of fewer than p distinct shifts is a forest. There is then no constraint on the local bit pattern apart from excluded roots. For mixed parameters, choose nonzero u,v with 0,u,v,u+v distinct. The rectangle with these four vertices uses steps u and v. Its four monic probes are of the form (x−m_e)²−d_e² with d_e∈{u/2,v/2} up to sign. Their polynomial product is a perfect square; outside the four roots exactly the eight even-parity assignments are allowed asymptotically, not all sixteen. Concrete replay over F₁₀₁ with u=1 and v=3:
~~~python
from collections import Counter
p = 101
vertices = (0, 1, 4, 3)
sq = {j*j % p for j in range(1, p)}
edges = tuple(zip(vertices, vertices[1:] + vertices[:1]))
labels = Counter(tuple(1 if (x-a)*(x-b) % p in sq else -1 for a,b in edges)
                 for x in range(p) if x not in vertices)
assert len(labels) == 8
assert all(sum(e == -1 for e in word) % 2 == 0 for word in labels)
~~~

The graph retains square-subproduct dependence and the joint admissible sign space. It loses the exact elliptic traces of particular overlaps and ignores the finitely many zero-root conventions; both can matter in exact local counts. A next test is separating design restrictions on the graph (e.g. its rank versus number of requested competing probes) from analytic cancellation when the graph grows with p.
