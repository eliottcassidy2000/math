# Ternary incidence over odd fields: exact small signed width, unbounded monotone width

2026-12-23. Extends the peer [four-incidence paired path compiler](https://github.com/eliottcassidy2000/math/commit/15f3b689f5a6e4ce2617502e72b3dae2978a39ba) and [signed graph Tseitin pathwidth theorem](https://github.com/eliottcassidy2000/math/commit/c84629553c249b30ec0f93cba12c6514b133959f). The graph identity holds for any finite abelian charge group with oriented two-incidence columns. Here even THREE incidences per column over an odd prime field destroy it. We obtain an exact bounded signed/nonnegative threshold with unbounded monotone character-sweep width, despite a unique full-support linear dependence.

## Compiler

Let H be any finite simple graph on named vertices 1,...,n, n>=2. Work over F_p for odd prime p. Equation rows are original vertices v and one helper row z_e for each original graph edge e=uv. Columns (unknown variables) are:
* a private path column between consecutive original rows j,j+1, with coefficients +1,-1;
* for each H-edge e=uv, one ternary column with coefficients +1 at u, +1 at v, -2 at z_e.

All coefficients are nonzero in odd characteristic. For p=3 the ternary columns are ALL +1. Assign row charges b with total B!=0. Give each variable an arbitrary positive integer read cost. Let W=max weighted number of columns incident to a row.

The transpose incidence kernel contains exactly the constant potential vectors, because private path columns force all original potentials equal, while 2 z_e=u+v forces each helper to that same value. Thus the entire system is inconsistent, with its only independent relation of full support. Every proper subsystem is solvable over F_p for every charge vector, since every proper set of rows is linearly independent. There is no hidden smaller contradictory subsystem.

We show:
1. Both the signed and the nonnegative consistent local marginal models first become impossible at cost W.
2. The minimum budget of a monotone sweep applying the final detecting character ONE time at each row equals pw(J)+1, where J is the primal column-adjacency graph with each column replaced by a clique of read-cost twins.
3. On bounded-degree large H, W stays bounded for unit cost but this monotone width can diverge. Thus the graph monotonicity theorem genuinely fails when passing from two to three incidences over odd fields.

## Exact signed threshold by fractional row-potential sweeps

For budgets k<W some maximum-cost row never occurs entirely inside a read-set. Omit it. A global solution to every other row exists by independence, so its point mass supplies legal nonnegative as well as signed marginals through budget k.

At budget W use a nontrivial additive character chi of F_p with chi(B)!=1. Fourier moments of a consistent signed family obey the row-shift identity: changing the row potential by any t in F_p multiplies the moment by chi(t b_v) whenever the union of the old and new Fourier supports has read cost within budget. This follows directly by multiplying the corresponding row parity equation by the original character, inside that read-set.

Start all potentials zero. Process original vertices in path order. Between steps keep:
    original potential x_v = 1 for processed v, 0 otherwise,
    helper potential x_(z_e)=(x_u+x_v)/2.
Then the Fourier support has only the one crossing private path column (or is empty at ends). All ternary columns exactly cancel. To process v, change x_v from 0 to 1. Only the incident ternary columns become active, and the private path seam before and after is contained in the at most two path columns incident to v. The union support is therefore contained in v's row, of cost <=W. Next update each incident helper by 1/2 to restore cancellation; this kills its sole column, without enlarging support. Both moves are legal row-shift steps.

At completion all original and helper potentials equal 1; Fourier support is again empty. Multiplying all phase factors gives chi(B)!=1, contradicting normalization m_empty=1. No real signed consistent family can exist; hence no nonnegative one. This proves exact threshold W. The essential freedom is that each helper is updated TWICE by 1/2, not just once by 1. In F3 it visits 2 before reaching 1.

## Monotone full-character sweeps and pathwidth

Restrict now to an order of the rows in which each vertex potential is updated from 0 to 1 exactly once. For any ternary column, every proper nonempty subset of its coefficients (1,1,-2) has a nonzero sum in an odd field. For a path column the same is clear. Therefore a column's Fourier coefficient is nonzero exactly when some but not all incident rows have been processed. The union of old and new support at a row step consists of precisely the columns whose interval from first to last incident row includes that step. These intervals give a path decomposition of J: each clique of columns sharing a row meets at that row's step, and all read-cost twins carry the same interval. Maximum bag size equals the sweep bottleneck. Thus cost >=pw(J)+1.

Conversely a path decomposition of twin-expanded J contains a common bag for the full weighted row clique (interval Helly). Choose that index for the row and sort rows by indices. A column interval in the resulting sweep fits in the common span of its twin intervals, since every incident row's chosen bag contains all its twins. At every sweep step all live columns' twins belong to that bag. Cost <=pw(J)+1. Equality follows.

This monotone width is NOT merely the usual optimization over arbitrary local character shifts, because the explicit fractional sweep is strictly more powerful.

## Unbounded strict example

Use a square grid H with side length growing. Unit weights give W<=Delta(H)+2<=6. The primal column graph contains L(H) on just the ternary columns: two H-edges sharing an original endpoint occur together in that original equation. Grid treewidth diverges (e.g. the standard grid crosses bramble). Replacing every bag of a line-graph decomposition by all its edge endpoints gives a tree decomposition of H, with bag size at most twice the old size, since incident-edge clique intervals meet. Hence tw(L(H))+1 >= (tw(H)+1)/2; in particular pw(J)+1 is unbounded. All proper subsystems remain satisfiable and every column has only two or three nonzero entries. This is a genuine failure of monotonicity even for a primitive unique all-ones dependence.

In characteristic two the helper coefficient -2 vanishes, and the full-support relation forces every nonzero binary column of incidence <=3 to have even incidence, hence at most two. For connected complete-support unique-dependency binary systems the graph theorem then applies. Thus the first possible higher-incidence boundary is four in characteristic two, three in odd characteristic. The two-prime spectral exception is not just a coincidental cut-width effect.

## Archive links

* [Abelian Frobenius character path gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md): row shifts are actual character paths; an intermediate fractional character potential can carry a defect without retaining all crossed ports.
* [Two-width Ferrers carry aliases](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md): the half update is a live additional register that restores cancellation in odd characteristic and fails in characteristic two.
* [Branch holonomy trace modular subquotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-holonomy-trace-modular-subquotient.md): the unique full dependency evaluates a nontrivial total character although every proper subsystem is soluble.
* [Paired path compiler](https://github.com/eliottcassidy2000/math/commit/15f3b689f5a6e4ce2617502e72b3dae2978a39ba) gives the even-character four-incidence alternative. The new distinctly ternary helper is an arithmetic version of the user’s parent-plus-children / odd-even transition.

No LS, SOS, absolute shtuka or actual-prime consequence is asserted.
