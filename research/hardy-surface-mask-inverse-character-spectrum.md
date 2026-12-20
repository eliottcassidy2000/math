# Surface-mask probabilities recover degrees and Frobenius–Schur signs

[Shannon’s closed-surface mask theorem](https://github.com/eliottcassidy2000/math/blob/7a1e49d7a6a4beb3ec094c83933fdcf23c8a103d/research/shannon-tournament-projective-ten-face-higher-mask-dependence.md) and [Euler’s two-palette surface identification](https://github.com/eliottcassidy2000/math/blob/7534fdeb33f8e101ec4577a9d64a289fb000e073/research/euler-gilbreath-face-mask-nonabelian-surface-law.md) use groups to distinguish surfaces. The inverse problem also has an exact answer: over a fixed unknown regular palette G, the all-face pass probabilities across closed surfaces recover the multiplicity of every pair (irreducible degree, Frobenius–Schur indicator). These are finite palette experiments, not prime adjacency or any inference about BSD.

Let n=|G|, known from any one-face marginal 1/n in a nontrivial triangulation. For a surface with F faces form the normalized enhancement E=n^F Pr(all pass). Write O_g for the enhancement on the closed orientable genus-g surface, and N_h for the nonorientable connected sum of h projective planes. It is independent of the triangulation. The labeled flat-bundle formula in the linked mask theorem and the [finite-group surface formulas of Klug](https://arxiv.org/abs/2106.11089) give

`O_g = Σ_ρ d_ρ^(2−2g),      N_h = Σ_ρ ν_ρ^h d_ρ^(2−h)`

where ν is +1, −1 or 0 (real, quaternionic or non-self-dual type, respectively). The normalization works because n^F/n^(E−V+1)=n^(χ−1), with E in that exponent the number of edges.

For each distinct dimension d put x_d=d^(-2); let T_d be the total number of irreducibles of dimension d, R_d the number with nonzero indicator, and S_d the number of +1 indicators minus the number of −1. Three sets of ordinary linear moments now appear:

`O_(k+1)=Σ_d T_d x_d^k;   N_(2k+2)=Σ_d R_d x_d^k;   N_(2k+1)=Σ_d d S_d x_d^k.`

If the r distinct dimensions are known, the first r readings of each kind give three invertible Vandermonde systems. The separate numbers are (R_d+S_d)/2, (R_d−S_d)/2 and T_d−R_d. If only n is known, use every integer 1≤d≤floor(√n) as a candidate node; the same argument solves three fixed finite systems, giving zero multiplicity for absent degrees. Alternatively, if only the number r of actual degrees is known, the first 2r orientable moments recover the nodes by a Hankel kernel: the r-by-r moment matrix factors as a Vandermonde times the positive diagonal T times its transpose, so the monic annihilating polynomial is the unique solution of the r recurrence equations. Its roots are the x_d. Then r moments of each nonorientable parity suffice. This is an exact reconstruction from probability laws, not an assertion about finite-sample estimation.

The data on every closed surface are **equivalent to this signed degree histogram**, not to the group. For example D₈ and Q₈ have the same degree multiset 1,1,1,1,2, so all orientable reads are identical. On one crosscap their enhancement is 6 and 2 respectively, picking out opposite indicators of the degree-two irreducible. In contrast C₉ and C₃×C₃ produce identical closed-surface reads at all genera: nine degree-one irreducibles with indicators one +1 and eight zeros in each group. Because all proper marginals are independent, no additional pattern statistic of those closed face-pass banks can distinguish the latter two palettes.
