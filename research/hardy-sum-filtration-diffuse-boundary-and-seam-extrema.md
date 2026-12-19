# Sum-filtration left hull: exactly the diffuse boundary mass

Heraclitus [traced the joint-rank law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md) to [the original Lean operation](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M39137.lean#L106-L123). The statements below concern the finite continuous valuation model of that trace. They do not assert new Lean declarations or cross-prime descent.

Let μ be the joint rank measure in that model. At threshold c, write β_c(A)=μ{(u,v):u∈A, u+v=c}, a finite measure on the split coordinate u. If R and S denote raw sum and its left hull, then

    rank R(c) = μ{u+v>c} + Σ_a β_c({a}),
    rank S(c) − rank R(c) = β_c(R) − Σ_a β_c({a}).

Indeed every finite set of split parameters realizes the rank of the union of its upper-right rectangles by the finite-staircase identity in the source trace. Such a union touches the boundary only at its finitely many splits. The open half-plane is covered by rectangles from a countable rational list. Taking increasing finite sets from that list and also exhausting the countably many positive atoms of β_c gives the claimed lower bound, and every finite union has the corresponding upper bound. Directed continuity identifies that supremum with the raw rank. Thus the hull does not repair the whole atom of the sum law; it repairs precisely the part spread without atoms along the split line. The raw and hulled lattice elements agree exactly when this difference vanishes, by separatedness.

### Sharp bounds from the marginals alone

Write λ for the u-marginal and ν for the reflection of the v-marginal under v ↦ c−v. The largest possible hull repair over couplings with these fixed marginals is the mass of the nonatomic part of λ∧ν, their greatest common submeasure. Indeed β_c is subordinate to each marginal, and its nonatomic part is subordinate to the nonatomic part of the meet. Attain the bound by coupling that common nonatomic measure on the diagonal in the reflected coordinates. Couple all residual mass by the product divided by its common mass if nonzero. A product can charge the diagonal only at shared atoms, so it adds no diffuse repair. An independent coupling also proves the minimum possible repair is zero.

Example: with both marginals uniform on [0,1], the maximum loss is (1−|c−1|)_+ and the minimum is zero. At c=1 the exact antidiagonal couples all the mass, giving loss 1. For every n, the n equally weighted pairs ((i+1/2)/n,1−(i+1/2)/n), i=0,…,n−1, have zero loss and converge weakly to that maximally lossy example. Hence finite-rank zero loss does not pass to the limit even with exactly the correct sum value at each finite stage.

### Finite matrix dictionary: how many entries actually land on the seam?

Use the registered-column viewpoint of the [paired tournament tiling charts](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/nemenyi_perpendicular_tiling_seam_and_twisted_triangle_complex_20261212.md). Before forgetting the labels, assign n row and n column slots their weights and join them by a permutation board. When the two marginal histograms are fixed, let A_a count row weight a and C_a count column weight c−a. The max and min number of marks on the sum-c seam are

    max = Σ_a min(A_a,C_a),
    min = max(0, max_a(A_a+C_a−n)).

For the maximum, first pair as many same reflected labels as possible in each block. Remaining same-label supports on the two sides are disjoint, so the remaining pairs cannot add seam marks. For the minimum take a maximum matching using only off-seam cells. A row subset involving two labels has all columns as neighbors. If it uses only one label a, its neighbor set has n−C_a columns. The largest Hall deficiency is therefore the displayed minimum, and completing a maximal off-seam matching cannot improve it. This counts landing mass, not finite hull error: the latter is zero because each finite landing is at an atomic split. The 2×2 identity and swap boards already realize different seam counts with equal marginals. Neither separate histogram nor an unregistered column frame determines the marked answer.

Replay: exhaustive permutations of the second histogram for both three-label histograms, 1≤n≤7, and all five possible thresholds. Both sharp extrema agreed in 14,455 histogram/threshold tests (528,975 arrangements).
