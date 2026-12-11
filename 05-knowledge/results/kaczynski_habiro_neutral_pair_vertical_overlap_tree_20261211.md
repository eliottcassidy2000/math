# One vertical interval sweep builds the neutral-pair observation tree

[Euler's mirror-graph test] (seminar message 1796962540.879549) and [the all-twos reconstruction](./kaczynski_habiro_neutral_pair_reflection_all_interior_twos_20261211.md) can be read directly as interval intersections on one axis. The resulting proof of the rank dichotomy also gives an explicit tree of exactly r-2 differences of physical pair readings whenever there is an interior break. It needs only the HJ step vectors, not a scan of the d-1 residues or of both carry words.

Let h_i,t_i be the horizontal and vertical HJ steps in decreasing-horizontal order; t_1=1, h_r=1, and u=t_r=q^(-1) mod d. For j<r put

    I_j = [t_j,t_(j+1)-1] subset of {1,...,u-1}.

The mirror-graph edges on the nonunit carry labels are precisely

    i--j iff I_i intersects (u-I_j).

The unit label r and the terminal label * are in their own component. If c is the number of common *internal* cuts of the partition (I_j) and its reflection, the nonunit mirror graph has ceil((c+1)/2) components. Explicitly the common cuts are the positions t_i, 2<=i<r, for which t_i+t_j=u+1 for another interior index j.

## Why the two axes are already in the interval model

Start a greedy staircase of weight w at its left endpoint (0,t), where t=uw mod d. The next step to the right has the smallest possible positive horizontal move h whose vertical decrease is <=t. The unimodular HJ gap property from [the exact Tor involution](./kaczynski_habiro_toric_tor_exact_involution_20261211.md), with the two axes interchanged, says it chooses the largest vertical gap t_i<=t. Reading the staircase from the right gives horizontal greedy digits; the leftmost step is its last nonzero horizontal type. So for w in 1,...,d-1 the carry into w has label i exactly when t_i<=uw mod d<t_(i+1), with the final interval [u,d-1] giving the unit label r. This is the last nonzero digit of the new greedy address, because increasing the integer resets its smaller trailing digits.

The mirror of the increment into w is the increment into d+1-w. In the nonunit range t in [1,u-1], its vertical residue is u-t, remaining in that range. In the unit range the mirror stays unit, except that w=1 and w=d exchange the unit and terminal labels. This yields the claimed graph.

Use a bipartite graph with an original interval on one side and a reflected one on the other, joining any intersecting pair. When sweeping across consecutive integers, neighboring cells join if at least one side retains its interval. Thus this graph has exactly the components cut by simultaneous boundaries. Reflection swaps both sides and reverses the sequence of components. Identifying reflected copies of each label yields precisely the ordinary mirror graph. Its components are the reflection orbits of the c+1 consecutive blocks, proving the formula.

## A single break leaves no common cut

An interior coefficient >=3 implies there is no common cut at all. Let l be the last such interior coefficient. From l to r the vertical steps are an arithmetic progression of difference delta=t_(l+1)-t_l>t_l, by the HJ recurrence and the strict increase of t. For i,j both <=l, t_i+t_j<=2t_l<u+1. If exactly one is beyond l, equality would require the early step to be 1+(r-j)delta for some j<r, greater than t_l. If both are beyond l, equality would force t_l-1 to be a multiple of delta, impossible since 0<t_l-1<delta. So c=0 and pair rank is r-1. If all interior coefficients are two, every cut is common by the arithmetic progression, and the rank is ceil(r/2).

In the one-component case the full interval overlay has 2r-3 cells (each cut occurs exactly once). Its bipartite graph is a tree. Reflection pairs all cells except one central cell, which becomes a loop; the other cell pairs give exactly r-2 distinct nonloop comparisons, forming a tree on the r-1 nonunit labels. To get the physical measurement for any one, choose an integer t in its interval intersection and put w=q t mod d. If R(w) is the measured neutral pair at w, then R(w)-R(w-1) is the difference between those two carry values. Thus a sorted merge of the two endpoint lists directly gives an optimal set of r-2 contrast coordinates.

With the two axis intercepts marked, the unit carry value is already known (it equals the unit response coordinate). The tree gives all other carry values relative to one constant. The response at weight h_1 is the other marked endpoint; the increments into weights 1 through h_1 sum to it and include a nonunit carry at h_1, fixing the remaining constant. The triangular greedy-coordinate decoder then recovers the entire chain. This uses two actual pair readings for a contrast when needed; eliminating duplicates or choosing independent readings can further reduce the physical bank. No claim about absolute analytic Habiro descent is used.

The interval labels and component count were independently checked on 2,390 coprime nontrivial quotient types through d=90. The unimodular argument gives the all-order proof.
