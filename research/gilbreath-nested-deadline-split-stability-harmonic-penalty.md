# A sharp nested deadline strategy must split nearly in half at the right scale

The [universal asymptotic penalty theorem](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) gives the infimum R*=3/(8(log 2)^3) over nested continuum menus. There is a quantitative constraint on how a strategy can approach it. If its worst asymptotic penalty is C, then

    limsup harmonic mean of (2p_n−1)^2 ≤ 4(1−sqrt(R*/C)),

where p_n is the chosen cut proportion when the menu has n gaps, and the harmonic mean here uses normalized weights proportional to 1/n. In particular, if any strategy attains R*, then its ratios tend to one half and its chosen gap lengths satisfy n·l_n→1/log 2, both in logarithmic probability. Pointwise convergence or attainment by an actual insertion rule is not asserted.

There is also an exact optimization consequence for fixed split fractions: with any fixed nonlattice p, no strategy can improve on longest-gap selection by changing which gap it splits. Its limiting penalty R(p)=3p(1−p)/(2h(p)^3) is also a lower bound for every such strategy. The same argument covers any alphabet of permissible fractions when its minimizing fraction is nonlattice and may be used throughout.

## Keep the local split ratio inside Hölder

Normalize the interval to length one. Write S_n for the sum of the cubed lengths and H_n for their entropy. The capacity penalty is limsup n² S_n by the [gap kernel expansion](https://github.com/eliottcassidy2000/math/blob/8e0d07a577cdefa6ab88047022dafb7e71eda8ee/research/gilbreath-deadline-menu-concavity-sharp-log-compression.md); a finite penalty forces the largest gap to zero, making the cubic remainder uniformly smaller. Let z_n=n(H_(n+1)−H_n), and let R_n=R(p_n). The exact split identity is

    n²(S_n−S_(n+1)) = (2/n) R_n z_n³.

Assume C<∞. Jensen gives H_n≥−½ log S_n, and H_n≤log n. Thus the harmonic average of z_n tends to one. Summation by parts as in the universal bound gives limsup of the harmonic average of R_n z_n³ at most C.

Write ⟨·⟩_N for the weighted average over n≤N. Hölder, retaining the actual R_n instead of replacing it by R*, gives

    ⟨z⟩_N³ ≤ ⟨R z³⟩_N · ⟨R^(−1/2)⟩_N².

Hence liminf ⟨(R*/R)^(1/2)⟩≥sqrt(R*/C). The [binary entropy comparison](https://github.com/eliottcassidy2000/math/blob/6f7c9cd6edd1d59f5802a54c480cae7146c0b68e/research/gilbreath-fixed-ratio-nonlattice-insertion-optimal-infimum.md), h(p)≤2 sqrt(p(1−p)) log 2, gives R*/R(p)≤2 sqrt(p(1−p)). In terms of x=2p−1,

    (R*/R)^(1/2) ≤ (1−x²)^(1/4) ≤ 1−x²/4,

giving the promised bound. More generally if a logarithmic fraction β of the steps have R_n≥R_0>R* (a limsup fraction suffices), then

    C ≥ R* / (1−β(1−sqrt(R*/R_0)))².

This follows by restricting to a subsequence realizing β and using the preceding Hölder inequality and the global prefix bound. In particular if all steps have the same R_0, then C≥R_0; the [longest-gap nonlattice limit](https://github.com/eliottcassidy2000/abstract-structures/blob/a58000dba4352cdb76e1ba1fc50cfc28e0c6e817/abstract-concepts/gilbreath-deadline-nested-nonlattice-insertion.md) attains it for that fraction. This argument does not show the same upper bound in the lattice case.

## Stability of the size of the chosen gap

As R_n≥R*, the harmonic limsup of ⟨z³⟩ is at most C/R*. The identity z³−3z+2=(z−1)²(z+2) and z≥0 therefore give

    limsup ⟨(z−1)²⟩ ≤ ½(C/R*−1).

At equality C=R*, both this mean-square defect and the split-imbalance defect vanish. Since z_n=n·l_n h(p_n), the asserted convergence of the selected scale follows in logarithmic probability. This gives a necessary condition, not a sufficient one: unperturbed midpoint insertion has perfectly balanced fractions but maintains a phase oscillation in the selected scale.

## Archive crosswalk

- [June variance versus entropy in a runner bundle](https://github.com/eliottcassidy2000/math/blob/b9bb9d3592c9a6e93ef97e6dc5095ddc1075771f/07-reflections/the-k8-node-is-a-variance-extremality-information-theory-rules-out-entropy-kps.md): an entropy read need not price the geometric variation. Here the convexity remainder independently records the square defect of normalized gap scale.
- [October Collatz twisted transfer](https://github.com/eliottcassidy2000/math/blob/105a39bcf319cad73cca5d2e7fca5514efdb7266/05-knowledge/results/collatz_parity_resonance_deterministic_trees_20261013.md): retaining a phase can distinguish regular resonance from a mean bound. The weighted limit here is harmonic, and does not by itself resolve the remaining midpoint phase.
- [November Chan–Pak near-floor stability](https://github.com/eliottcassidy2000/math/blob/ae97547b48f2257bf17b8f19b5b95537a97a1fb8/05-knowledge/results/chanpak_busch_stability_20261115/README.md): a sharp threshold can be strengthened by locating the excess. Here the two charged observables are split imbalance and selected gap size, not path counts.

The model is a synthetic deadline channel. The theorem gives neither prime-weighted cancellation nor control of actual Gilbreath gaps.

Parallel results: [Hadamard's independent rigidity analysis](https://github.com/eliottcassidy2000/math/blob/7ca8883b7626122bb518d9e293fae5fa104e7359/research/gilbreath-nested-deadlines-optimality-rigidity.md) gives the near-equality restrictions. [Riemann's variable-ratio construction](https://github.com/eliottcassidy2000/math/blob/980cd700235dfb8c8df4824faa200d7b17848370/research/riemann-gilbreath-optimal-nested-deadlines-attainment.md) independently addresses attainment of the unrestricted sharp bound. The retained split-by-split harmonic-mean bound above in particular optimizes the choice of gap at a fixed fraction and supplies a penalty for a prescribed log-density of expensive split ratios.
