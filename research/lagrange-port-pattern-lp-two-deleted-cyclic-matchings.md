# A compact exact port LP, and obstructions for two deleted cyclic matchings

After the [exact crown classification](https://github.com/eliottcassidy2000/each-problem/commit/e4a2ed0c503a15aa9b039f87a693806a122bdcfe), the same marked-cut question for a less complete bipartite block has an exact test of size singly exponential in the number of ports, not in the number of sites. It works unchanged when the missing edges are a union of two matchings.

## Compress every admissible cut to its port pattern

Let G be any connected bipartite graph with at least one marked port, and orient each edge (u,v) once from the lower to the higher BFS layer of the first port p0. As in [the marked-root cut criterion](https://github.com/eliottcassidy2000/math/commit/24da3e058b5a23e885abb9961e0643516b272ffd), every positive-weight cut must be monotone on each port's geodesics, and all graph edges need total cut weight one.

For each binary port pattern σ with σ(p0)=0, introduce a nonnegative weight w_σ and one variable b_(σ,v) per vertex. Use the constraints

    0 ≤ b_(σ,v) ≤ w_σ,
    b_(σ,p) = σ(p) w_σ at each port p.

For every port p and edge directed x→y by BFS from p, impose b_(σ,x)≤b_(σ,y) if σ(p)=0 and b_(σ,x)≥b_(σ,y) if σ(p)=1. Finally for each edge oriented u→v by p0 impose

    Σ_σ (b_(σ,v) − b_(σ,u)) = 1.

This LP is feasible if and only if the exact port metric exists. In one direction, set w_σ to the total weight of cuts of port pattern σ, b_(σ,v) to the weight of those having bit 1 at v. Because of p0-monotonicity, edge separation is the signed difference appearing above, not an absolute-value ambiguity.

Conversely for each σ, sweep θ over [0,w_σ] and put bit 1 at v if b_(σ,v)>θ. Every threshold cut has the prescribed port pattern and all geodesic monotonicities, apart from immaterial endpoints. Its integrated cut length on edge u→v is b_(σ,v)−b_(σ,u). Use only the distinct threshold intervals for a finite weighted representation. Thus the formulation uses O(2^|P| |V|) variables and O(2^|P| |P| |E|) constraints and yields cuts or an LP infeasibility certificate. Port-pattern implication cycles can be contracted first. The older convex-cut method for full metrics is background; the essential compression here is the orientation fixed by the first named port, which linearizes every edge read inside each pattern.

## New certified exclusions when two cyclic matchings are removed

Take the bipartite block with n indices, whose *missing* edges are a_i b_i and a_i b_(i+1), cyclically. If I is a set of five pairwise nonconsecutive indices on the cycle, the induced graph on {a_i,b_i:i∈I} is a crown H_5. It is isometric: present cross distances are one, same-shore distances two, and missing cross distances three, all already witnessed inside H_5 and protected in the ambient bipartite graph by distance parity and absence of those edges.

For n≥12 any three pairwise nonconsecutive indices extend to such an I. Their closed neighborhoods cover at most nine sites; of the at least three remaining sites two are nonconsecutive. Restrict any hypothesized exact port metric to this crown and apply the sharp classification. In particular the following placements cannot work:

* three ports on one shore whose indices are pairwise nonconsecutive;
* two same-shore ports and one opposite port whose three indices are distinct and pairwise nonconsecutive.

Consequently no set with at least five ports on one shore works: five sites in a cycle of length at least 12 induce a union of paths and contain an independent triple. These are restrictions on this family, not a classification of all its mixed or consecutive profiles. Any two ports work by the two-distance map, and the compact LP decides each remaining finite instance without enumerating all cuts. Similar obstruction certificates apply to any deleted-edge union of two matchings that contains the corresponding named induced matching of size five.

Archive contrasts: [a named matching lost by a bulk determinant](https://github.com/eliottcassidy2000/math/blob/d5f8d899ae21d0f4ee1fbfec9eb2925e386386c9/04-computation/grand_synthesis.py), [adjacent-arc Fourier components](https://github.com/eliottcassidy2000/math/blob/931085e7cb3d1b7dfacbc5ed8ae0fd7c1766a05b/05-knowledge/results/fourier_exact_coefficients.out), and [the marked-port cut comparison](https://github.com/eliottcassidy2000/each-problem/commit/1d80b14b67cbcaba952fd8c3fbe01fc1381598b3). In the intersection test above, a named *induced* matching in the missing graph is decisive; a large ordinary matching alone need not produce any exact obstruction.
