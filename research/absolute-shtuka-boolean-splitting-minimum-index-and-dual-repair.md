# The exact finite-index price of a rationally split Boolean family

[Littlewood's integral link test](./littlewood-absolute-shtuka-integral-boolean-splitting-smith-test.md) detects whether the index-one repair exists. Here is the quantitative answer when it does not. Work over Z or a DVR O, with a finite free lattice L, saturated marked submodules A_i, and a common adapted decomposition after passing to the fraction field K. An adapted sublattice M⊆L of full rank is required to split the induced marks M∩(A_i⊗K), not just to contain some marked vectors.

Order the masks S_1,…,S_m with strict supersets before subsets. Put W_S=L∩⋂_(i∈S)(A_i⊗K), W_empty=L, and let F_j be the saturation in L of W_(S_1)+…+W_(S_j). In the free quotient F_j/F_(j−1) define J_j to be the image of W_(S_j). Then
```
minimum [L:M] = product over j of [F_j/F_(j−1) : J_j].
```
Over a DVR read this as a sum of lengths, or a product of residue-field cardinalities to those powers. Each factor is an exact Smith calculation in a **saturated prefix**, not just the torsion size of a link quotient.

## Lower bound and attainment

In any rational common basis, W_S⊗K is the sum of blocks with masks containing S. The order ensures its intersection with F_(j−1)⊗K consists of precisely the strict-superset blocks. Thus J_j has full rank in its indicated quotient, and its kernel in W_(S_j) is the saturation of the strict-child sum. In a genuinely adapted M, the vectors with mask S_j map to a subgroup of J_j. The intersections M∩F_j are precisely the prefixes of its direct sum of mask blocks, so determinant indices multiply in this filtration and give the stated lower bound.

To attain it, for each j lift a basis of J_j to W_(S_j). Their union is an independent rational basis with the correct filtration intersections: each mask block maps isomorphically onto the exact-mask graded block, and the vectors in masks containing i lie in A_i⊗K and already have its full rank. Their O-span is therefore adapted, and agrees with all prescribed graded images J_j. This shows the product is order-independent even though the individual factors depend on the linear extension. It gives a construction, not just a valuation inequality.

## Local link defects can overcount, and minimum-index repairs need not have the same Smith group

In O^3 take primitive lines e_1, e_1+πe_2, e_1+πe_3, and mark the three saturated planes spanned by their three pairs. The rational exact-mask lines are forced; every pair of those lines has index |O/π| in its saturated plane, while the three planes together already span L. Multiplying the individual link torsion sizes thus charges three digits. The exact minimum repair is the sum of the three original lines, of index |O/π|²: the prefix formula charges only two. This phenomenon is invisible to the yes/no link test.

For variation at a fixed optimum, use L=O^4 and the marks
```
A_1=<e_1,e_2,e_3>,  A_2=<e_1>,  A_3=<e_1+πe_2>,  A_4=<e_3+πe_4>.
```
The exact-mask rational lines of the last three proper marks are forced; the remaining mask-{1} vector may lift as e_3+u e_2. The minimum index is |O/π|², by the three forced primitive lines and the projected lattice of A_1 after them. All choices u attain it. Yet for u=0 the comparison quotient is (O/π)^2, whereas for u=1 it is O/π²: after eliminating e_1 and e_3 the relations are πe_2=0 and πe_4=u e_2. Thus a smallest-volume repair is not a canonical object with a fixed Smith profile.

## Enlargement and shrinking can have different prices

Minimal adapted enlargement of L is the dual of minimal adapted shrinking for the annihilator family in L^*. For the [all-arity circuit](./absolute-shtuka-n-filtration-primitive-subcharts-hidden-smith.md) with v_i=e_i for i<n and v_n=e_1+…+e_(n−1)+π^h e_n, the rational line decomposition is unique. The largest split sublattice is the direct sum of primitive line intersections, with index |O/π|^h. The smallest split superlattice is instead the sum of the coordinate projections of L onto these lines. Since e_n=π^(−h)(v_n−Σ_(i<n)v_i), each of the n coordinates acquires the denominator π^h. Its index *over L* is |O/π|^((n−1)h), not |O/π|^h. Over an unramified Witt DVR these concrete examples can use π=p, and all the named displayed steps are compatible with the coefficient Frobenius fixing the coordinate frame. The general prefix theorem does not claim a Frobenius-stable choice of lifts.

## Archive connections

- [Primitive CRT quotient versus centered Smith torsion](./gilbreath-width45-integral-smith-torsion-versus-petersen.md): take the actual saturated quotient before reducing rather than relying on an averaging denominator.
- [Bounded-exterior Hamilton response](./fermat-tournament-bounded-exterior-hamilton-response-factorial-smith.md): the marked response module and its index give more than the rational rank. Here the separate graded images similarly determine the least repair index.
- [Continuation map](../05-knowledge/results/research_continuation_map_20261208.md): the norm/height program needs to distinguish determinant cost from a named integral comparison. The u=0,1 example gives that distinction within one fixed family, before imposing any height inequality or any arithmetic application.

These are linear-lattice statements only. They do not construct an absolute shtuka, an arithmetic Frobenius transport, or a height bound for an arithmetic conjecture.
