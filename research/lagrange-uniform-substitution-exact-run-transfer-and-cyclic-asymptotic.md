# Exact repeated visits in uniform tournament substitution

This completes the repeated-visit sector left out of [KPS's positive all-cycle lower bound](https://github.com/eliottcassidy2000/each-problem/commit/0c9770c0e9428573d0a402627ba8579ae0a18af5). It uses Hamilton paths directly, rather than trying to assign independent weights to quotient cycles which revisit the same block.

## The full ordered slot polynomial is sufficient

For a nonempty module B, let F_B(r) count covers of its vertices by r **ordered**, nonempty, vertex-disjoint directed paths. Equivalently Q_B(z)=Σ_r F_B(r) binom(z,r), where Q_B(c) counts assignments to c labeled possibly empty path colors, each nonempty color supporting one directed path.

For a quotient tournament G with adjacency A and blocks indexed by i, set D=diag(u_i) and define the formal quotient-walk series

    W_G(u) = 1 + 1ᵀD(I−AD)^(-1)1.

The constant term corresponds to the empty word. Other terms count quotient words whose adjacent entries are connected by a quotient arc, weighted by a variable for each visit. For any positive integer c,

    Q_{G[B_i]}(c) = Σ_r [u^r] W_G(u)^c · ∏_i F_{B_i}(r_i).

To prove it, compress each colored directed path into its sequence of maximal module runs. Each color gives a quotient word, possibly empty. For every module, order all its run occurrences first by color and then by position. Assign a cover by that many nonempty directed paths in this fixed order. Uniform interblock orientations make concatenation valid, and compression recovers all inputs. This is a bijection, with no bound on repeated visits except module size. As a result equal module slot polynomials are stable under arbitrary uniform tournament substitution, including for the full output slot polynomial by polynomial identity. The proof does not cover selective attachments. It also applies to a loopless digraph quotient with missing arcs if the substitution has those same missing cross arcs.

## Cyclic quotient: exact formula and the repeat-visit scale

For C3 with arbitrary nonempty modules let F_i(q) be their respective ordered covers. Every quotient walk starting in i is a segment of the infinite cyclic word. A spanning path visits all three blocks. Thus

    H = Σ_(q≥1) [
          3 ∏_i F_i(q)
          + Σ_i F_i(q+1) F_(i+1)(q) F_(i+2)(q)
          + Σ_i F_i(q+1) F_(i+1)(q+1) F_(i+2)(q) ].

The indices are cyclic. This yields 3159 for C3[C3,C3,C3] from slot counts (3,6,6), not just the lower bound 783. Other literal path-DP controls include 45 for three transitive pairs, 2721 for three transitive triples, 23 for transitive sizes (1,2,3), and 1685 at (4,3,2).

For three transitive modules of equal size m, put R=log 2 and V=(1−R)/(4R²). Then

    H(C3[TT_m,TT_m,TT_m])
      ~ [3√3/(4π R(1−R))] · (m!)³/(m R^(3m)).

Indeed F_m(q)=q! S(m,q) and the sum over q is the ordered Bell number B_m. Its marked exponential generating series is 1/(1−u(e^z−1)). Near u=1 the unique closest pole is ρ(u)=log(1+1/u); its contribution to the coefficient of z^m is (1+u)^(-1)ρ(u)^(-m−1) with uniformly exponentially smaller analytic remainder. At u=e^(iθ) away from θ=0, the closest pole stays a fixed distance outside |z|=log 2: equality in |e^z−1|≤e^|z|−1 on that circle requires z=log 2, then u=1. This is uniform on compact θ-arcs. Fourier inversion and a quadratic expansion of log(R/ρ(e^s)) at s=0 give the uniform local Gaussian law for K_m with probabilities F_m(q)/B_m, mean centered at m/(2R), variance parameter Vm. Concretely, near θ=0 the normalized characteristic function is the analytic prefactor times the m-th power of R/ρ(e^(iθ)), with modulus bounded by exp(−c mθ²); away from zero use the annular pole separation. Rescaling Fourier inversion gives uniform o(m^(-1/2)) error in the point probabilities.

Any of the three shifted triple products in the cyclic formula, divided by B_m³, sums to (1+o(1))/(2πVm√3). This follows by replacing the two shifted factors using the uniform local limit, then integrating their Gaussian square against the weak limit of the third. There are nine such terms counting cyclic starts, so multiply by 9 and B_m³; the pole at R gives B_m~m!/(2R^(m+1)). The factor m^(-1) is the cost of synchronizing three actual run clocks. On a directed k-cycle quotient (as a digraph for k>3), the same fixed-k proof synchronizes k clocks and replaces 9/(2πVm√3) by k²/[(2πVm)^((k−1)/2)√k].

## Archive splices

* [First-return shuffle tiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-shuffle-midpoint-first-return-tiles.md): compress to physical runs while retaining the vector of visits. The spectral behavior of a scalar walk count is not enough for the run-allocation convolution.
* [Clean cycle-return buckets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-cycle-return-buckets-exact-projected-cancellation-lattice.md): the useful independence comes only *after* correct boundary labels are fixed. Here block covers become independent once their ordered run occurrences are named.
* [144→1440 return veto versus Pell mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-144-1440-return-veto-and-marked-pell-receipt.md): same gross multiplier can retain different visit receipts. Here the complete multinomial slot profile is sufficient for uniform recurrence, whereas a single Q(2) read is not.
* Plasma [word_values L943–1015](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L943-L1015) separates residue concentration from raw distinct numerators. That is a different repeated-label problem; the cyclic tournament transfer does not give a Collatz result.
