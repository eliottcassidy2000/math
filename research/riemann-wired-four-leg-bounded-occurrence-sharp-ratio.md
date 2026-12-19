# Exact loss at occurrence four and a sharp bounded-occurrence law

Use the [wired four-leg cover reduction](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md) and the [fixed-profile exact loss](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md). The latter says that assigning 3q elements to k named triple rows, with n1 receiving one element, costs exactly max(n1,k−q) after optimizing universal legs. Let tau be the minimum cover size and suppose each element occurs in at most d triples.

**Result.** For d≤4, the optimum loss is exactly tau−q. For each fixed d≥5 the best uniform upper bound relative to tau−q is the sharp factor 3(d−2)/[2(d−1)]. Neither identity computes the minimum cover itself.

## The two shared ports form a graph

Take a minimum cover C of size tau. Call an element private if it occurs in just one row of C. Every row has at least one private element, since without it that row could be dropped. Assign all private elements to their forced rows and let s_j count rows with j private elements.

Each row of type 1 has two distinct shared elements. Represent the row by an edge joining those shared elements, allowing parallel edges. Let H be this multigraph, with no unused vertices. Giving a type-1 row one extra element to eliminate its singleton means matching that edge to one of its endpoints, without repeating an endpoint. For a connected component with e edges and v vertices the maximum matched rows is min(e,v): in a tree root and assign each edge to its child, and otherwise take a spanning unicyclic subgraph, give the cycle edges distinct endpoints around the cycle, and orient the branches away from it. A length-two cycle of parallel edges works the same way. The remaining shared units can be assigned arbitrarily to containing rows; no row ever receives over three distinct elements. It follows that the minimum singleton count supported on C is exactly sum (e−v)_+ over these components.

Let v(H) be the number of shared elements appearing as vertices of H. Every shared element outside H occurs in at least two type-2 rows of C, each of which has only one shared slot. Thus the total number of shared elements is at most v(H)+s2/2. Counting private and shared units in 3q gives

    3(tau−q) ≥ 2s1 − v(H) + s2/2 ≥ Σ_(e>v) (2e−v).

For the last inequality every component omitted has 2e−v≥0, including a single-edge tree. Now 2e≤dv in each component, because an element is incident to at most d rows in the entire input. For d≤2 no component has e>v. For d≥3,

    3(e−v)/(2e−v) ≤ 3(d−2)/(2(d−1)).

Hence the singleton count is at most that factor times tau−q. Plug into max(n1,tau−q), and use the existing lower bound tau−q.

## Sharp finite examples, not just a limit in d

For d≥5 take three disjoint d-page books: each has d distinct triples on a common two-element spine, one private leaf per page. The universe has 3(d+2) elements, tau=3d, q=d+2. Every page must be used; at most two pages per book can take an additional spine element, and choosing them distinct attains n1=3(d−2). Thus V/(tau−q)=3(d−2)/[2(d−1)] exactly. Taking d→∞ recovers the unrestricted 3/2 bound. Here d is an occurrence cap on elements in the cover instance; the analogy with book size in Erdős #600 does not establish a threshold result there.
