# The pinned lower sheet price is an integer cut certificate

The [fixed-support upper extreme](https://github.com/eliottcassidy2000/abstract-structures/blob/324786edb784326cc7ac922e955def036a11c962/cards/marked-ray-escape/lucas-fixed-support-upper-extremes.md) needs only two extremal vertices. The [unpinned lower extreme](https://github.com/eliottcassidy2000/math/blob/c5791c8b4232da8171f1da41a2256aadde918f12/research/gilbreath_split_pair_eulerian_budget_and_parity_cutoff_20261214.md) only needs parity. At the **pinned** lower extreme, there is an exact cut certificate, including a polynomial recovery algorithm and a sharp failure of independent local repairs.

Fix the retained oriented graph of the two tournament sheets on odd t>=5 seeds. Some arrows are already prescribed and contribute p_i to signed degree; let F be the remaining free-edge graph with degrees f_i. For any target integer interval [A,B], set
```
l_i = max(0, ceil((A-p_i+f_i)/2)),
u_i = min(f_i, floor((B-p_i+f_i)/2)).
```
There is a completion whose signed degrees all lie in [A,B] exactly when l_i≤u_i for every i and, for each vertex subset S,
```
e_F(S) ≤ sum_{i in S} u_i,
e_F(S)+|delta_F(S)| ≥ sum_{i in S} l_i.
```
Here e_F counts internal free edges and delta_F is its boundary. A free edge must assign its one tail to one of its endpoints, and the resulting signed degree at i is p_i+2·(assigned tails at i)−f_i. An internal edge consumes one tail within S and a boundary edge can supply at most one extra, proving necessity.

For sufficiency, first assign all tails within the upper capacities (standard capacitated matching from edges to endpoints). Its Hall cuts reduce to e_F(S)≤u(S): for any edge set, use S equal to its endpoint set. Then deal with a vertex below its lower capacity. Starting there, traverse an edge to its current owner whenever the edge is owned by the other endpoint. If a reachable vertex has more than its lower capacity, a path of tail reversals transfers one unit from it to the deficient vertex, leaving every other count unchanged. Otherwise in the entire reachable set S all cross edges have their tail within S (an outside owner would be reachable), and the total currently assigned there is e_F(S)+|delta_F(S)|. But it is below l(S), since every reached vertex is at most its lower capacity and at least the start is below. This contradicts the second cut test. Therefore the repairs always finish, in at most |E(F)| successful transfers. Failure at either stage yields a specific violated cut. A max-flow implementation tests the initial Hall constraints without listing subsets.

Scanning [A,B] within [−(t−1),t−1] gives the exact minimum range R and an attaining orientation; the symbolic Lucas cut price is L(t²−t)+LR/2, L=2^(t−1). No interpolation in the graph of orientations is needed. An independent finite replay compared the cut conditions with brute-force orientations on 2,792 generated pinned cases on 3–7 vertices; all decisions matched.

## Zero-range repair and a six-vertex obstruction

Since signed degrees sum to zero, range zero means every finished signed degree is zero. The criterion reduces exactly to
```
p_i ≡ f_i (mod 2) for each i,   |sum_{i∈S} p_i| ≤ |delta_F(S)| for each S.
```
Indeed the required free tail count on S is (sum f_i−sum p_i)/2 and sum f_i=2e_F(S)+|delta_F(S)|; use both cut inequalities. The singleton cuts include the bounds on the individual target tail counts.

Example: take two free triangles on {0,1,2} and {3,4,5}, joined by the single free bridge 2–3 (add an isolated seventh seed if desired). Pin arrows 1→3, 1→4, 2→4. They give p=(0,2,1,−1,−2,0). Every vertex can independently attain zero among its local choices, and all final signed degrees are even. But the cut S={0,1,2} has pinned total 3 and only one free crossing edge. Hence zero is impossible, and evenness plus total zero forces range ≥4. Orient both free triangles cyclically and the bridge 3→2 to obtain final signed degrees (0,2,0,0,−2,0); the minimum range is exactly 4. This cut even rebuts testing only edge-degree magnitudes: the pins form a coherent nonlocal excess that cannot be moved by the unique free crossing.

Three atlas routes: [Lucas cut overload accounting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-flow-cut-budget.md) motivates keeping a cut's capacity when several sites use it; [quadratic descent repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/quadratic-descent-repair-degree.md) distinguishes a permissible fixed lift from independently permissible charts; and [fixed-size Frobenius parity census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-fixed-subset-sharp-density-asymptotic.md) distinguishes a structural constraint from the frequency of seeing it. This is a graph certificate for a symbolic Lucas sheet price, not a proof of the prime wall or a global arithmetic gluing object.
