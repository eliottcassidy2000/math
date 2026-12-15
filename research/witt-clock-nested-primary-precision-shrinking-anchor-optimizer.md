# The shrinking-anchor selector for nested primary Witt clocks

For [arbitrary pair radii](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7c07cacd1cd0b1f5cb01e37ee043c3d7c61ba1f4/sources/witt-clock-arbitrary-weighted-pair-radii-rank-two.md), selecting precision is weighted vertex cover in the one-digit case. There is a different exact tractable regime from the [bipartite cut](https://github.com/eliottcassidy2000/math/blob/5ed5fadbbe10df2b35bab8f234c3fe4ecc240b32/research/witt-clock-digit-loss-layered-cut-and-half-integrality.md): **coefficient subgroups totally ordered by inclusion**, with no condition on the conflict graph.

Suppose each clock individually gives descent through its cap \(u_i\), including any common prescribed columns, and let \(w_{ij}\) be its pair radius. Write \(G_i\) for its coefficient subgroup. For each digit \(t\ge1\) and candidate anchor \(i\) with \(u_i\ge t\), define the saturated active set
\[
D_t(i)=\{j:u_j\ge t,\ G_j\subseteq G_i,\ w_{ij}\ge t\}.
\]
Take \(w_{ii}=+\infty\). Assign to state \((t,i)\) the sum of the nonnegative rewards for retaining digit \(t\) over \(j\in D_t(i)\). Between consecutive layers allow \(i\to i'\) iff
\[
G_{i'}\subseteq G_i,\qquad w_{ii'}\ge t .
\]
Allow termination after any layer, including before the first. The longest path in this **layered acyclic graph** gives the exact optimal retained-digit reward. Given explicit per-digit rewards this is polynomial, using at most \(N^2\) transitions per layer for \(N\) clocks. One writes down a maximal anchor at every layer, not the whole compatible cluster.

**Why this works.** For nested coefficient subgroups at a fixed precision, compatible clocks agree on the smaller cyclic subgroup. Conversely agreement on that subgroup suffices: one clock with the larger subgroup supplies the entire action. In particular all clocks in \(D_t(i)\) are literally restrictions of the same action, and form a compatible bank at depth \(t\).

If \(j\in D_{t+1}(i')\) along an allowed transition, it has enough cap at \(t\), its subgroup lies inside \(G_{i'}\subseteq G_i\), and its action at \(t\) is obtained by restricting first from \(i\) to \(i'\), then from \(i'\) to \(j\). Hence \(D_{t+1}(i')\subseteq D_t(i)\). This makes the membership of each clock a prefix and produces a feasible precision profile. The unequal-precision gluing theorem produces its one integral frame.

Conversely from any feasible profile, choose an active clock of largest subgroup at each nonempty layer. The next anchor was already active at the preceding layer, so its order cannot increase and the transition is allowed. Saturating each of these chosen layers enlarges the original active set, still with legal nesting, so cannot lower its reward. Thus the longest path attains the real optimum, not a relaxation.

Single-depth specialization: choose any largest permitted subgroup and one residue action there; take all restrictions that fit. Equal-order specialization: the layers are a prefix tree; one may instead try each clock as a deepest anchor and set all other retained precisions to the minimum of their cap, the anchor cap, and their pair radius. The chain proof does not extend to incomparable groups: there may be no physical anchor realizing the product order. That is exactly the point where the general conflict graph or higher-arity torsor obstruction is needed. All claims concern the finite local repair optimizer, not global arithmetic height.
