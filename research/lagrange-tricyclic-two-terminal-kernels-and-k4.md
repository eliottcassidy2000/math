# Two-terminal color kernels and the tricyclic K4 core

Following the [typed theta calculation](https://github.com/eliottcassidy2000/each-problem/commit/607511b86fe604bca2a65c7dcd8ea91f470dc81b), let the connected incidence skeleton have excess β = (#incidence edges) − (#nodes) + 1. The weight under discussion is the absolute linear chromatic coefficient of the graph on cycle occurrences. The first tricyclic layer has β=3, i.e. physical support k−r−2.

**Any two-terminal piece still reduces to equality versus inequality**, irrespective of the number of cycles or mixture of occurrence and site joints inside it. Its terminals must mean actual occurrence-color ports. For each positive integer q, proper colorings with an assigned terminal pair depend only on its equality class, by permuting color names. The two precolored counts are polynomials: they are the chromatic polynomial with terminal vertices identified, divided by q, and that with a terminal edge added, divided by q(q−1), respectively (an already incompatible identified pair gives zero). Thus the replacement is B(q)+[A(q)−B(q)]δ_ab. This applies in particular to all two-port separations of tricyclic kernels, even with physical-site branches in the interior. It does not identify all ports of a site branch: a physical site of degree d requires its d incident occurrence colors to be pairwise distinct.

**Occurrence-only kernels have an exact connected-subgraph formula at every excess.** Suppress chains of binary physical sites and degree-two occurrence vertices to obtain a multigraph K with integer path lengths L_e≥1, measured in edges of the occurrence overlap graph. Loops and parallel arms are allowed at this multigraph level, and parallel binary contacts identifying the same inequality at length one cause no difficulty. Given endpoint colors u,v the path transfer is

    (-1)^L δ_uv + ((q−1)^L−(-1)^L)/q.

This follows by taking powers of the off-diagonal all-ones coloring matrix. The removable constant term of the quotient is (-1)^(L−1)L. Expand the paths by choosing equalities on an edge set F; summing original vertex colors gives q^c(F) for c(F) components of the graph of equalities on all branch vertices. Only spanning connected F contribute linearly, and after the common sign is removed the absolute weight is

    sum over connected spanning F: (-1)^(|F|−|V(K)|+1) ∏_(e notin F) L_e.

Indeed, multiplying the coloring coefficient by (-1)^(v_subdivided−1) yields exactly the displayed sign per term. Tree appendages and off-core site branches multiply by their local factorials as in the unicyclic result.

At β=3, a four-arm banana still has only a two-occurrence boundary, and its exact weight is

    abcd − (a−1)(b−1)(c−1)(d−1).

This is the signed sum over nonempty equality sets, including when some arm lengths are 1. For the tricyclic K4 kernel with legs L1,...,L6, the answer is instead

    sum over 16 spanning trees T of K4: ∏_(e notin T) L_e
      − sum_(i<j) Li Lj + sum_i Li − 1.

Every four-edge subgraph of K4 is connected, which explains the full quadratic subtraction. At all L=1 the result is 16−15+6−1=6. At a common path length L it is 16L³−15L²+6L−1. The four-arm banana has common-length formula 4L³−6L²+4L−1. The cubic leading term reads different branch architecture despite equal excess.

**Which reduction fails at K4?** Each binary arm remains a two-terminal equality transfer. But eliminating one K4 occurrence with three remaining terminal colors a,b,c gives the function q−#{a,b,c}, not a product of independent pairwise factors for the three remaining edges. A symmetric product of pair factors would have to satisfy f_all-equal f_all-distinct²=f_exactly-one-pair³. Here (q−1)(q−3)²≠(q−2)³ (at q=0 these are −9 and −8). Even allowing distinct pair factors cannot fix it: the three exactly-one-pair evaluations are all equal, forcing the same ratio of equal to unequal factor at each edge. Thus a genuine three-terminal equality-partition kernel arises in vertex elimination even for binary joints. It is not a failure of the connected-subgraph formula, which sums whole equality components rather than replacing this eliminated star by independent new edges. A clique of three physical-site ports is another native three-color constraint, pairwise as a constraint before elimination but not safely collapsed by forgetting one of its ports.

Historical crosswalk: [Toda's two-state transfer](https://github.com/eliottcassidy2000/math/commit/b828c0dfed84ee0c215daf221ffff75d62a9f52a), [no-revisit versus independent modes](https://github.com/eliottcassidy2000/math/commit/3564d8cbed535ffb1a7a803687bbd3256e3e17d9), [finite Fredholm logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114). The new failure is stronger than “three arms meet”: two scalar classes still suffice across an actual two-port separator; the first obstruction here is the irreducible three-port *elimination* factor.
