# The 39-sidecar, the alternating 63, and cubing's actual cut action

## 1. A literal realization of 8·1+4·3+2·5+1·9

Use R=Z/16 and let a run over its nonzero elements, stratified by v=v_2(a)=0,1,2,3. The strata contain 8,4,2,1 elements. For each a take the nonzero elements of ker diag(2,a) on R², identified up to simultaneous negation. That kernel is C2×C_(2^v). When v≥1, inversion fixes four elements including zero, so the number of nonzero sign-orbits is (2^(v+1)−1+3)/2=1+2^v. When v=0 the kernel is C2, giving one. This gives **exactly 39** sign-orbits, in the requested decomposition. The construction supplies a concrete interpretation of the four weights; it does not assert that it was the only intended source of them.

Now impose the actual alternating block [[0,a],[-a,0]]. Its kernel is instead C_(2^v)×C_(2^v): pairing forces the same valuation on both coordinates. The same nonzero sign quotient has weights 0,3,9,33, hence total **63**. To read literally at size eight, append three invertible unit alternating blocks; the kernel and its sign-orbits are unchanged. Over Z/2^d the two totals are (d+1)·2^(d−1)−1 and 2^(2d−2)−1, respectively, by summing over the same valuation fibers. Thus 39 can be produced by holding one C2 sidecar fixed; it is not the paired kernel count of this alternating family. Neither total is a theorem on the PPVW distribution.

Multiplication of a by 3 preserves each kernel, since 3 is a unit over R. The coefficients of valuations 0,1,2,3 rotate with respective cycle lengths 4,2,2,1; multiplication by three acts within the four weights, it does not change one weight into the next. That is the correct relation between the valuation flag and the tripling address.

## 2. An 8×8 picture does not determine a kernel

Deleting a 5×5 corner from an all-ones 8×8 grid leaves 64−25=39 ones and binary matrix rank two. Another 39-one matrix of binary rank eight is the all-ones upper triangular matrix (including diagonal, weight 36) with row 6 XORed with row 1 in zero-based indexing. The replaced row has weight five instead of two. Rank one is impossible at weight 39: its support is a Cartesian product, and no two positive integers at most eight multiply to 39. Putting these two binary grids B into alternating off-diagonal blocks [[0,B],[B^T,0]] gives actual 16×16 alternating matrices with equal support mass but nullities 12 and 0. Counting all ones of an 8×8 binary alternating matrix gives an even number, and counting strictly above the diagonal gives at most 28; so neither readout of a literal order-eight alternating matrix has mass 39. For an arbitrary 8×8 Boolean support indexed by six bits, odd total mass also forces the top algebraic-normal-form monomial (sum all evaluations modulo two), so 39 is not a quadratic mask on these six coordinates, regardless of row rank.

[PPVW](https://jvoight.github.io/articles/bounded-ranks.pdf#page=23) models Mordell–Weil rank by nullity of growing integer alternating matrices, and the finite Tate–Shafarevich group by alternating cokernel torsion; rational torsion instead indexes the population in its §8.3. Nullity and pairing, not number of filled cells, are the matching observables. As a finite control, a uniform binary alternating 8×8 matrix has ranks 0,2,4,6,8 in multiplicities 1; 10,795; 5,622,036; 149,920,960; 112,881,664 (sum 2^28). At rank 2r choose its radical and a nondegenerate alternating form on the quotient: the count is [8 choose 2r]_2 times |GL(2r,2)|/|Sp(2r,2)|. This is not PPVW's integer-box asymptotic. Compare the [prior mixed-column PPVW audit](../deficit_fixedpoint_fano_20261201/README.md): historical lower bounds, heuristic upper thresholds, and diagram weights should not be pooled.

## 3. Golden cubing really does act on all five-site cuts

In the [signed-frieze chart](../signed_frieze_cut_necklaces_20261206/README.md), retain labels 0,…,4 and a cut bit c_i at each label, modulo global complement (fix bit 0=0). The oriented sine chart is obtained by writing lifts modulo 10. For k odd and invertible modulo 10, define
    F_k(c)_(ki mod 5) = c_i + floor(ki/5) mod 2.
The remainder is the new pentagon position and the quotient supplies the sign of the lift. The ordinary base-five carry identity gives F_l F_k=F_(lk mod 10). In particular F_3 has order four on the sixteen cuts, although golden conjugation is order two on traces. F_3²=F_9=F_(-1), which is relabeled converse on the switched tournaments: sin(−π(j−i)/5) changes the sign of every arc. Therefore the height sees only the square quotient of this marked action.

The exact cycles of height readouts under F_3 are
    (1,11,1,11), (9,9,9,9), (11,1,11,1), (11,1), (15), (9).
Thus cubing interchanges **all five marked height-1 cuts with all five marked height-11 cuts** and reindexes positions by j→3j. It is not a height swap on the 9 or 15 fibers. The sign carry is algebraically a gauge: choose c_i=i mod 2 and use i mod 2 = (ki mod 5)+floor(ki/5) mod 2. That cut is fixed, and changing origin to it conjugates F_3 to the permutation of four nonzero positions. This does not make the height invariant under the gauge change. As a caution against identifying full carrier spaces, on the sixteen residues modulo 16, ×3 has 1,1,2,2,2,4,4 cycle sizes, whereas F_3 has 1,1,2,4,4,4. They cannot be conjugate, despite having the same order and the same number of states.

## 4. The five positions have a precise ternary outward lift, before Collatz halving

The [odd multiplication-table core](../session255_modular_collatz_20261111/central_table/README.md) consists of the paired inverse-of-four values ±1/4 and does not itself detect primality. The [signed prime-marked edge note](../collatz_prime_marked_edges_20261201/README.md) explains the separate sign and valuation guards. Here one can make the homogeneous tripling relation precise: for ε=±1,
    y=2x+ε,  f_ε(x)=3x+ε,  2f_ε(x)+ε=3y.
For every odd modulus this is a conjugacy between the unhalved affine step and multiplication by 3. At modulus five the homogeneous address is literally the pentagon reindexing of the golden cut action. The pentagon also retains the mod-ten sign lift, which the mod-five position alone forgets.

For m=5·3^a, the Chinese remainder theorem splits y→3y into the five-position permutation at 5 and the nilpotent tree at 3^a. The five periodic sites form one fixed point and one four-cycle. Every one has two new immediate predecessors off the periodic component, and then full ternary branching down to depth a. At depth d≥1 there are 2·3^(d−1) vertices per periodic root. A vertex's depth is exactly a−v_3(y mod 3^a) if its 3-component is nonzero. This is an all-depth outward tree on the finite modular carriers, not a claim that the bare map on positive integers, or the signed Collatz graph, has this shape.

At an even modulus the half-unit cannot serve as an additive origin. The exact replacement is to lift x mod 2^d to odd y=2x+ε mod 2^(d+1). Then the unhalved affine map has two cycles of length 2^(d−1) for d≥2, since 3 has that order on the odd units of the larger ring (LTE). Finally, if one actually removes k factors of 2 after the odd step, the centered update changes to
    y'=(3y+ε(2^k−1))/2^k.
The valuation and additive correction return. Hence neither the ternary modular tree nor the golden carry is a proof of Collatz or of Hamiltonian count coverage.

Run node replay.js to check the dyadic sign-orbits, rank contrast, all sixteen cut trajectories, and finite ternary lifts.
