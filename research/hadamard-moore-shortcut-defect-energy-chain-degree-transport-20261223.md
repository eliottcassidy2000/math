# Moore shortcut-defect energy and directed-path degree transport (pass 150)

Directory 000089: operational technology excluded. Independent continuation of [Moore pentagon poset law](https://github.com/eliottcassidy2000/math/commit/a36b6b41459ec817aa936ffe11b1f80be24f171d) and Shannon's signed pentagon frame. Conditional Moore graph diameter2/girth5, degree d, v=d²+1.

## Exact defect decomposition
For an arbitrary edge orientation, N3,N5 count pentagons of absolute circulation3 or5. Let V count directed length-three paths whose unique diameter-two shortcut is not directed the same way. Each such path lies in its unique pentagon. A pentagon with 4 forward arcs has exactly two bad directed 3-runs; a directed pentagon has five; balanced contributes none (its possible three-run has good shortcut). Thus

    V=2N3+5N5,
    max-frame-bound − actual cut-projection-energy/4 = (V+N5)/v.

The second identity follows from sum circulation² excess =8N3+24N5=4(V+N5), divided by the tight-frame factor 4v. This is an exact discrete defect budget: a nonclosing three-path costs one unit; a wholly directed pentagon adds one more after counting its bad paths. It distinguishes cyclic orientation failures rather than just aggregate circulation.

Let o(x)=outdegree. Fix directed 2path x→u→v. For each outgoing neighbor y of v, path x→u→v→y is simple (girth), and its good shortcut x→z→y uses z∈N^+(x)\{u}. Distinct y give distinct z: otherwise z and v have two common neighbors. Hence number of bad successors at this initial path is at least (o(v)−o(x)+1)_+. Summing over every directed 2path counts each bad directed3path once. Therefore

    V >= sum_{x→u→v} max(0, o(v)−o(x)+1).

The same holds reversing all edges, with in-degrees. In a regular graph these are the same scalar bound. Consequently an orientation can be ruled out as a tight-frame equality candidate purely from its degree change along any marked 2path, and quantified loss follows even without enumerating pentagons. Degree-level equal classes of a balanced orientation admit no directed 2path, so their induced orientation is source/sink and every level class is bipartite.

## Strengthening along a long actual chain
Suppose balanced, and x=u0→...→u_L=y with L>=2. Reachability is DAG plus 2path closure as before. For each j>=3, unique short-cover w_(0,j) joins x to u_j. These vertices and u1 are distinct outgoing neighbors of x, all comparable to y (since w_(0,j)<u_j<=y). There are L−1 of them. For every outgoing neighbor z of y, directed path x→(short cover)→y→z has a good shortcut x→w→z; the w's are distinct and INCOMPARABLE to y because w and y share a sink z. Thus their image is disjoint from the L−1 comparable neighbors, giving sharp transport inequality

    o(x)−o(y) >= L−1.

This proves longest path length at most degree range+1, sharper than iterating the two-step inequality (which loses every other step). For a hypothetical degree57 graph, Hoffman coloring lower bound9 and DAG path coloring force L>=8, hence degree range>=7 (divergence range>=14). This is a necessary structural constraint on any frame-saturating orientation, not an existence contradiction.

## Small exact defect census
Petersen, 2^15 orientations, count penalty N3+3 N5=0,1,...,14:
1320,1200,2280,3360,5160,1920,4040,1920,3960,2160,2040,1248,1080,480,600.
Replay by 2-subsets of five labels, disjointness edges, enumerate 12 simple pentagons once and absolute orientation sums. Defect one occurs, so no blanket evenness/squared-charge improvement can follow from parity alone.

## Atlas roots
- [Cyclic lattice complement congruence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-critical-random-complement-congruence.md): small residual versus actual full-dimensional transport.
- [BSD exact lattice return clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-ordinary-jet-exact-lattice-return-clock.md): distinguish existence of short return from its marked first defect.
- [Anchored Paley branch moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md): named branch separates moment categories.

Gauss's divisor cumulant distinction (total vs boundary) and Shannon's Moore signed frame point in the same direction: the penalty decomposes into actual bad directed paths and an extra cyclic term. Degree57 existence and equality remain open.
