# The second unipotent Jordan readout from marked prime tournament counts

Extends [Shannon's singleton reader](https://github.com/eliottcassidy2000/math/blob/1825741a5c162c4886a9cd7dbdc0ab60249fa38a/research/shannon-a000568-unipotent-jordan-singleton-asymptotic-reader.md). Here the next asymptotic scale sees the number of size-two blocks, but through nested *opposite-shore* flags, not through two-dimensional Jordan modules themselves.

Let p be a fixed odd prime, V=F_p^d, 0≠N with N^p=0, T=1+N, k=dim ker N, s=#singleton blocks, r=k-s, and t=#blocks of size at least three. Write L(a)=(p^a-1)/(p-1) for a≥0. Let B(V) count all T-invariant additive tournament connection sets, P(V) those prime as tournaments, D=B-P, and put

    b(n,j)=2^((p^(n-1)+(p-1)p^(j-1)-1)/2),   c=2^((p-1)/2).
    A = 2c [L(r)b(d-1,k)+(L(k)-L(r))b(d-1,k-1)].
    H = b(d-2,k).
    Q = 2^((p^2-1)/2)-(p+1)c^2.
    G = [r choose 2]_p (zero if r<2).

For sufficiently large d, uniformly in the partitions of d with largest block ≤p,

    (D-A)/H = 2 G Q - c^2 [L(t)L(r)+(L(r)-L(t))L(r-1)] + o(1).

Here A is the sum of *all* line and hyperplane module event counts, not their union. The coefficient is an integer; nearest integer rounding eventually gives it exactly. At fixed d,k,s it is strictly decreasing in t, since L(r)-L(r-1)=p^(r-1)>0 (r>=1). Hence the same scalar prime-board count eventually determines both s and t, including the number r-t of size-two Jordan blocks. Unlike the first reader this uses a signed residual, so omitting the nested line/hyperplane overlap would lose the new information.

## Proof

The cyclic order-p Burnside formula in Shannon's note is b(n,j) for any n-dimensional invariant section with j-dimensional fixed space, also if its action is trivial. For a proper nonzero marked subspace K, the event that K is a module has B(K)B(V/K) boards. All subgroup modules of an additive tournament form a chain (Shannon's proof); if there is any proper module, its unique minimum/maximum subgroup module is marked. Thus D is the alternating sum over nonempty chains of proper nonzero invariant subspaces, with a product of B on successive sections. This follows by inclusion-exclusion on the subspace events: the intersection of a nested chain is exactly the iterated substitution, and incomparable events are disjoint. The outermost 1- and (d-1)-sections contribute exactly A because the r nonsingleton bottom directions give L(r) superior lines, and duality gives the same superior hyperplane count.

For d≥7, every remaining chain with a section of dimension d-2 has unique such section. It is either a final section after two dimensions, an initial section before two dimensions, or a central section between two one-dimensional ends. The section's fixed dimension is at most k: restriction and quotient each cannot increase the number of nilpotent Jordan blocks. Those with fixed dimension below k are negligible after division by H, since their power-of-two factor is smaller by at least 2^(-(p-1)(p^(k-1)-p^(k-2))/2) and the two other dimensions have bounded total size. Chains without a dimension ≥d-2 section have product ≤2^((p^(d-3)+p^3-2)/2), by convexity applied to section sizes with total d and max d-3. The all-chain count is at most p^O(d^3) (encode ordered bases for each of ≤d subspaces). As k≥d/p, both errors are o(H) uniformly.

For a final large section V/K, dim K=2, its fixed dimension equals k iff K⊂im N: rank on quotient is rank N−dim(im N∩K). The signed sum for the two-dimensional left prefix is P(K), since a proper line module of K is the only possible finer partition. If N on K is a single length-two block, it has exactly one stable line, B(K)=2^(p-1)=c², so P(K)=0. Otherwise N|K=0, the plane is in im N∩ker N of dimension r, there are G planes, and P(K)=Q because the p+1 line events are disjoint. The contribution is GQ. By duality the same count and factor hold with initial large section: annihilator sends a codimension-two subspace to a two-plane in the dual, and the quotient's nilpotent type is transposed. Both contributions have positive sign.

A central large section is H0/L0 with a stable hyperplane H0 containing a stable line L0. It has k fixed dimensions iff H0 contains ker N and L0⊂N(H0)∩ker N. Indeed the restricted rank drops by one exactly when H0 contains ker N, and the quotient rank then drops by one exactly for that line condition. Stable H0 already contains im N. Parameterize superior H0 by nonzero functionals up to scale on the r nonsingleton block tops. The bottom subspace im N∩ker N lies entirely in N(H0) iff the functional vanishes on every size-two top. To see this, a preimage of a bottom is the second vector in its block; its top coordinate is zero unless the block has size two, and all alternate preimages differ by ker N, already killed by the functional. Exactly L(t) of the H0 have this vanishing. For the other L(r)-L(t) hyperplanes, the intersection N(H0)∩ker N is a hyperplane in the r-dimensional bottom space. Thus the exact count of superior mixed flags is L(t)L(r)+(L(r)-L(t))L(r-1). Each gives c² H with negative sign. There are no finer sections of either one-dimensional end, which completes the coefficient calculation.

## Numerical control and consequence

At p=5 take partitions (4,2,1^m) and (3,3,1^m). Their dimension, number of blocks, singleton count, and number of size-p blocks all agree for every m. Hence even their full affine action cycle indices agree by Shannon's formula. At r=2, Q=4000, c²=16, G=1. Mixed flags are respectively 11 and 36. The second residual coefficients are 7824 and 7424; their difference is 400. Therefore for all sufficiently large m the marked prime-board counts differ at this second scale, even though the entire first-scale expression agrees.

Finite exact mixed-flag enumeration independently checks the formula at (p;partition) = (3;2,1,1), (3;3,2,1), (3;2,2,2), (3;3,3), (5;4,2), (5;3,3), (5;2,2,2), (5;4,1,1), with totals 0,7,52,16,11,36,186,1. Enumerate projective nonzero functionals on nonsingleton tops, apply N to every vector in each kernel, count distinct nonzero outputs killed by N, and divide by p-1. These checks concern flags, not the asymptotic cutoff.

## Three archive transfers

- [THM-3088 punctured projective-direction algebra](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/01-canon/theorems/THM-3088-punctured-projective-direction-algebra-and-exceptional-parity-saturation.md): the punctured line is the scalar orbit, not merely the antipodal orbit for p>3. We use projective line counts for the **module labels**, retaining the full antipodal sign count c inside each label.
- [Five-direction Grassmann alias](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/research/grassmann_five_direction_first_four_moment_alias_partition_gain_20261214.md): partition-lattice Möbius cancellation detected a fifth moment after four identical ones. Here chain inclusion-exclusion cancels the two-dimensional Jordan prefix entirely and reveals the mixed flag instead.
- [Cross-wedge Hodge rank-metric flags](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/05-knowledge/results/hodge_cross_wedge_rank_metric_20261210.md): the rank-two detector and simple-generated selector budgets separate; here too the rank-two marked carrier itself has no prime contribution unless trivial. The informative new direction is the intersection between rank-one shores, not an arbitrary rank-two selector.

Next check: subtract the exact contributions of all chains with a section of codimension ≤2, then analyze codimension-three sections. The present result is a marked-action classification step, not a formula for all unmarked tournaments or a proof of an unrelated conjecture.
