# Unmarked single-center cap-two insertion is NP-complete

Euler’s [exact neighborhood rule](https://github.com/eliottcassidy2000/each-problem/blob/5f5d0e4474c5fade3d71cb49c26fcc263b71ff80/erdos-600/neighborhood-matching-exact-single-center-insertion.md) and the [live-slot donor matching](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md) leave open whether allowing *all* nonneighbors, without a selected candidate list or paired restriction, may make the single-center optimizer easy. It does not: given a graph with exactly one triangular page per edge, a marked center v, and k, deciding whether k spokes can be inserted at v while keeping every edge in one or two triangles is NP-complete. The proof gives an affine exact optimum, not just a yes/no gadget.

## Local objective with a paired triangle at each original vertex

Start with a triangle-free graph R on n original vertices and m edges. For every edge xy, keep xy and add one private triangle {x,y,z_xy}. For each original vertex x add a private triangle {x,a_x,b_x}. With only original vertices and their private a,b partners eligible, and no old slots at these vertices, consider a choice X of selected originals:

- If x is unselected, taking both a_x,b_x contributes two eligible vertices, adjacent only to each other in the chosen link.
- If x is selected and its degree in R[X] is zero, take both partners, contributing three vertices including x.
- At selected degree one, take at most one partner, contributing at most two.
- At selected degree two, take neither partner, contributing just one.
- Degree above two is infeasible.

The selected originals of degree zero form an independent set of R. Consequently the total is at most 2n+α(R), and equality is achieved by choosing any maximum independent set of originals and all private partners. This bound works for arbitrary unpaired selections; it is not a restriction imposed on the optimizer.

## Realize the eligibility conditions in the graph itself

Add the center v. For each edge-witness z=z_xy, introduce three fresh pairs w_i,w'_i (i=1,2,3) and three fresh vertices t_i. Add the six indicated triangles

    {v,w_i,w'_i},        {z,w_i,t_i}       for i=1,2,3.

All these new names are private to z and to i. The resulting graph is cap one: the original graph R is triangle-free, and each new triangle is the only triangle on its edges. In particular, for each w_i its old link consists of the two disjoint pairs (v,w'_i) and (z,t_i).

At v, every z has three old slots w_i and is therefore ineligible in any cap-two insertion; that exclusion is enforced by the graph, not by an input candidate mask. Each t_i has precisely one old slot w_i, is adjacent to no other eligible vertex, and has a slot disjoint from all other t's. All 3m such spokes can be taken freely. The vertices x,a_x,b_x have no old slots at v. This exhausts the graph’s nonneighbors of v (other than v itself). Hence

    optimum at v = 3m + 2n + α(R).

Every new triangle uses v, so the exact neighborhood rule ensures all old edges away from v remain cap-two. Membership in NP follows by counting pages after a proposed set of inserts. For NP-hardness from unrestricted Independent Set, first replace each edge of a graph H by a path of length three. The resulting subdivided graph R is triangle-free. With old selected vertex set X, the two new subdivision vertices on an edge contribute one to the best independent set unless both old endpoints are selected, in which case they contribute zero. Thus α(R)=|E(H)|+max_X(|X|−e_H(X))=|E(H)|+α(H): removing at most one endpoint per edge makes X independent, and an independent X achieves equality. All reductions are polynomial.

This shows why the matching theorem needs its donor closure or another structural hypothesis. It does not make #600 itself a complexity problem about arbitrary marked vertices of arbitrary hosts; an extremal graph may offer additional structure not present in the reduction.
