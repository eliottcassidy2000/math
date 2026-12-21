# At most two exceptional spectral ranks in the union versus XOR comparison

Use the equal-size comparison U_a □ K2 versus X_(a+1) in [Gauss's block reduction](https://github.com/eliottcassidy2000/math/blob/e9d412065946f3b83b15e395b1fc97f9f6008be6/research/gauss-erdos600-retirement-full-laplacian-blocks.md). Rather than isolating all 4a+2 shared-radial eigenvalues, there is a rank-two one-sided bound: for the sorted eigenvalues λ of the padded union and μ of XOR,
    λ_(i+2) ≥ μ_i
where both indices exist. This is not the unshifted dominance conjecture. It follows from an explicit orthogonal identification with exactly two negative directions in the difference of the two Laplacians, uniformly in a.

Identify all vertices of nonempty support on the shared a axes by shore sign and the last binary coordinate h. There are two unmatched vertices on each side. On the union side denote them o0,o1, one origin for each h. On the XOR side denote the unmatched two last-coordinate singletons by e+,e−. Match their normalized difference to o0 and their normalized sum to o1. This is an orthogonal map, not a vertex relabeling.

Inside each sheet, away from these origins, the shared punctured-cube and last-coordinate edges are identical. On the shared singleton vertices at h=0 both graphs have matching edges, but only the union has the two origin incidences, so the difference is identity there. At h=1 both have one origin incidence per singleton, and only the union has matching edges across shores, giving diagonal 0 in the reflected even sector and 2 in the reflected odd sector. All origin off-diagonals to singletons use only the normalized constant on the a singleton sites of each such sector; the complementary singleton contrast directions therefore contribute only positive or zero diagonal terms.

In the origin basis (o0,o1) the difference block is [[a−1,−1],[−1,a+1]]: the union origin degrees are 2a+1 with mutual edge, whereas XOR degrees are a+1 with mutual edge, diagonalized by reflection. The constant singleton mode at h=0 even couples to o0 by −sqrt(2a) and has diagonal 1. The constant singleton mode at h=1 odd couples to o0 by +sqrt(a) and has diagonal 2. The constant singleton mode at h=1 even has diagonal zero and couples to o1 by −(sqrt(2)−1)sqrt(a). The h=0 odd singleton mode has diagonal 1 and no origin coupling. Eliminating the positive singleton modes by Schur complement leaves
    [[−3a/2−1, −1, 0],
     [−1, a+1, −(sqrt(2)−1)sqrt(a)],
     [0, −(sqrt(2)−1)sqrt(a), 0]].
Eliminate the first negative diagonal entry. The remaining 2 by 2 block has negative determinant, so adds exactly one negative and one positive direction. No other modes contribute a negative direction. The difference is consequently positive semidefinite after adding a suitable positive correction of rank two. The min–max principle (intersect a spectral subspace with the kernel of that correction) gives the stated shifted inequality. Equivalently, at any spectral threshold the padded union can have at most two more eigenvalues below it than XOR. The unresolved unshifted comparison must eliminate at most two simultaneous deficits per threshold.

This is an exact comparison within the subdouble ternary model, not unrestricted Erdős #600.
