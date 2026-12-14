# Weighted shared pair stencils: separate phase tariffs from parity

This is a transfer from weighted graph covers to the raw-contact model in the [motif-covering atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/06695e0f9ee9c0c4fc0d733f73d69f49f2b016b6/abstract-concepts/two-contact-inverse-motif-covering-and-pair-repair.md). It extends the [uniform shared pair clipping calculation](https://github.com/eliottcassidy2000/math/commit/e5d1352e3c250a1c0874017bb132250b9710c356). It is not a prime-gap or pair-query bound.

Let a finite graph (loops allowed) have positive vertex tariffs w. A loop imposes 2x_v >= m. Integer nonnegative marks cost w·x and each edge demands x_u+x_v >= m. Let W=w(V), α=max independent w(A), and δ=max independent [w(B)-w(N(B))], with the empty set allowed. Then

    C(2k+r) = k(W-δ) + r(W-α),   r=0 or 1.

Thus the even-layer slope is the fractional vertex-cover price τ_f=(W−δ)/2. The odd surcharge over mτ_f is exactly the one-cover integrality gap (W−α)−τ_f. The uniform site benchmark mW/2 can be wrong in the *linear term*, not merely in the odd surcharge.

**Coarea proof and all optimizers.** Clip at m, which never raises cost. Write m=2k+r. For j=1,…,k, let B_j={v:x_v≤k−j}, H_j={v:x_v≥k+r+j}; for r=1 put A={v:x_v≤k}. The low sets are independent (including the loop condition), and N(B_j)⊆H_j. Counting each mark above/below baseline gives

    w·x = kW + r(W-w(A)) + Σ_j [w(H_j)-w(B_j)].

For r=0 ignore A. Hence the lower bound. With strictly positive tariffs, equality iff each B_j maximizes deficiency, H_j=N(B_j), and (when odd) A is maximum weight. In particular every optimum decomposes by nested levels into k minimum two-covers and, if odd, one minimum one-cover.

**Attainment with the same two banks for every m.** Choose a deficiency maximizer B and a max-weight independent A. Replacing A by B∪(A\N(B)) loses at most w(A∩N(B)) ≤ w(N(B)\N(B∩A)) ≤ w(B\A); the last inequality is maximality of B compared with B∩A. Thus choose A containing B. Set y=0 on B, 2 on N(B), 1 otherwise; set z=0 on A and 1 otherwise. Then x=ky+rz is feasible and has the stated cost. The proof also handles graphs with isolated vertices. For the triangle a,b,c with tail c–d–e and w(e)=3, all other prices 1, one has W=7, δ=2 and α=4. The answer is 5k+r·3; the tariff imbalance and odd surcharge both genuinely occur.

**Infinite phase rail.** For finitely many forbidden distances on Z with tariffs of period P, compute τ_f per site using the finite P-phase quotient, retaining loops. Averaging any periodic fractional assignment by translations through multiples of P projects it to this quotient with identical cost per site. Half-integrality follows, for example, from C(2k)=k C(2): approximate any fractional cover by ceil(m x)/m and take even m→∞. Thus an optimal two-layer price already lives on the original tariff period P. The one-layer price per site is the complement of the maximum weight independent density. Compute it once as a maximum mean cycle on the finite memory graph of legal binary words (memory=max distance), retaining position mod P. The maximizing cycle has a period divisible by P, so it can be merged with the two-layer optimum; applying the finite formula on the common cyclic quotient yields the exact price for every multiplicity. In particular **one common period suffices for all m**. For uniform prices the fractional price is 1/2 by translation averaging, recovering the shared-distance rule.

Background: [Herzog–Hibi–Trung, vertex-cover algebras](https://arxiv.org/abs/math/0512423) already show generation in degrees at most two for graphs, implying the price recurrence for simple graphs. [Butenko–Trukhanov, weighted critical sets](https://www.sciencedirect.com/science/article/abs/pii/S0167637706000952) give the critical-set extension principle used in the compatibility step. The useful additions here are the cyclic stencil transfer, explicit nesting/equality rules, and the separation of phase tariffs from the odd surcharge. A finite cross-check used 270 weighted graphs of orders 1–6, with possible loops and six multiplicities each (1,620 exact brute-force comparisons).
