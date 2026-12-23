# Exact tournament metagraph radius to balanced scores

Continuation of the nearest-balanced distance theorem (math commit c9c3dcb699502092b8df3ccf0854189968174671). We obtain the exact global extremum and the strongly connected extremum.

For n=2k+1 odd, H={i:d_i>k}, L={i:d_i<k}; u_i=d_i−k on H, v_i=k−d_i on L. The direct transport formula 2D−M and max-flow/min-cut imply
dist(T,regular)=max_{A⊂H,C⊂L}[Σ_A u_i+Σ_C v_i−e(A,C)],
with e(A,C) the arcs A→C. Indeed min cut in the direct network costs (D−u(A))+e(A,C)+(D−v(C)). Let a=|A|,c=|C|,s=a+c and B the remaining vertices. Expand:
u(A)+v(C)−e(A,C)
= binom(a,2)−binom(c,2)+k(c−a)+e(A,B)−e(C,B)−e(C,A)
≤ binom(a,2)−binom(c,2)+k(c−a)+a(n−s)
= s(n−s)/2.
The integer maximum is k(k+1)/2.

For n=2k even, by converse assume H={d_i≥k} has h≥k, L the rest. Set a_i=d_i−k, b_i=k−1−d_i, q=h−k. The augmented direct max flow chooses q optional surplus units at high vertices. For cut A⊂H,C⊂L, the auxiliary common supply crosses at cost min(q,h−|A|); the rest costs Σ_(H\A)a_i+e(A,C)+D−Σ_C b_i. Hence the distance to ANY nearly regular tournament is
max_{A,C}[Σ_A(d_i−k)+Σ_C(k−1−d_i)−e(A,C)+max(0,|A|−k)].
The expansion bounds this by s(2k−1−s)/2+max(0,a−k). If a≤k, this is at most k(k−1)/2. If a>k, use a−k≤s−k to bound by (s−1)(2k−s)/2, again max k(k−1)/2. Converse treats h<k.

Thus exact worst nearest-balanced distance is R_(2k+1)=k(k+1)/2 and R_(2k)=k(k−1)/2. Transitive tournaments attain these bounds since their minimal score-surplus D equals R_n and distance≥D. Both the odd and even radii are literal triangular numbers.

**Strongly connected extremum is exactly one less:** for odd n≥3 and even n≥4, maximum distance among strongly connected tournaments is R_n−1. Equality in the cut bounds requires all arcs A→B, B→C and A→C across the indicated pieces, because every missing-arc penalty must vanish. At any maximizing s, 0<s<n; at least one of A,C is nonempty and B is nonempty, so these relations force a proper directed cut and violate strong connectivity. Integrality gives ≤R_n−1. Starting with the transitive tournament and reversing its top-to-bottom arc makes it strongly connected (the directed Hamilton cycle follows the old order and closes via the reversed arc). Its optimal score surplus is exactly R_n−1, hence it attains the bound.

The formulas isolate the distance of extreme score layers in the tournament metagraph. They give a concrete transitive/intransitive threshold, link the prior odd/even Moore axis, sorted score water-filling, and Young staircase triangular cardinalities. They do not prove Chan–Pak.