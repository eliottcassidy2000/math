# Four leaf branches have girth six, giving a conditional 3,042-read bank

Refine [Hardy's four-branch forest construction](https://github.com/eliottcassidy2000/math/blob/f6d938398f215027ea266ff5e193a95f75cbcb7e/research/moore-57-four-branch-induced-forest-observation-bank.md). The same four-group chart keeps at least **154** leaves in an induced forest, not merely 150. The root and 53 unused hubs form a disjoint star, so the forest has at least **208** vertices. Its complement is a worst-case fixed observation bank of at most **3,042** sites if the degree-57 Moore graph exists. This does not apply to the separate imposed-pin budget.

## The four-group cover avoids pentagons

The matchings give a locally bijective graph map from the four-group leaf graph to K4. A simple cycle projects to a cyclically nonbacktracking closed walk of the same length: the two neighbors of a cycle vertex map to distinct neighbors in K4. A cyclically nonbacktracking walk of length five cannot repeat a vertex, since a repetition would split it into closed segments, one of length at most two. A loop is impossible and a two-edge closed segment backtracks at its internal vertex. But K4 has no simple 5-cycle either. Since the host already has no triangles or squares, this particular leaf graph has girth at least six. We are not inferring girth six for arbitrary Moore survivor sets.

## Every component has at least sixteen vertices

In a connected component, the four fiber sizes agree by the bijective matchings. Trivialize the matchings from branch 0 so all three are identity. Write a,b,c for the three oriented matchings 1→2, 2→3, 1→3, in this trivialization. Each must be fixed-point-free, since the triangles through 0 do not lift to triangles. With one sheet this is impossible. With two sheets all three are the transposition, so the square 0–1–2–3–0 lifts to a square. With three sheets all three are 3-cycles. View them as additive increments in F3. The squares 0–1–2–3–0 and 0–2–1–3–0 prohibit a+b=0 and −a+c=0. Thus b=a and c=−a, giving a+b−c=0 in F3 and making the triangle 1–2–3–1 lift to a triangle. Hence the number of sheets in every component is at least four and its order is a multiple of four.

## Count the forest componentwise

Use Liu and Zhao's cubic induced-forest estimate, as stated in [Kelly–Liu, Theorem 1.2](https://arxiv.org/pdf/1603.03855#page=3): for the present girth-six components the lower bound is 7n/10−3/10. Their excluded small graphs or cut-edge assemblies of triangle blocks cannot occur at girth six. For n=16 and n=20 the bound rounds up to 11 and 14 respectively, each at least 11n/16. For n≥24, 7n/10−3/10 ≥ 11n/16 directly. Sum over all components, connected or not: at least (11/16)·224=154 leaves survive. The extra star is disjoint because the four selected groups' own hubs were not kept, and each leaf has just one hub.

The additional payoff from the named transport is twofold: a possible host pentagon projects to no admissible five-step loop in this chart, and a small fiber cannot realize the required triangle/square relations. Neither fact follows from the fact that the chart is cubic.
