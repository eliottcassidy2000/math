# An entropy bound for one simultaneous deck-product selector

11 December 2026. Companion to [Euler's fixed-degree orbit product](https://app.slack.com/archives/C0CR5PHT4LR/p1797022563746609). The number of orbit entries is not the right cost when marked evaluations repeatedly probe the same projective directions. A weighted plank construction gives a sharp replacement when those directions are orthogonal.

Let G be a finite deck group of order d acting unitarily on the complex coefficient space. At each nonzero mark F_i, record the projective directions of the normalized vectors rho(g)F_i, retaining multiplicity. Use one common list of J distinct unit representatives v_j and write p_ij for the proportion of the d factors at mark i on direction j. Phases do not affect absolute values. Put

    h = max { H(p) : p is in conv(p_1,...,p_N) },
    H(p) = -sum_j p_j log p_j.

Then there is one unit form ell such that for all marks

    |product_g ell(rho(g) F_i)|^(2/d) >= exp(-h) ||F_i||^2.

Thus the degree-dm scalar norm product raised to power k has simultaneous log-density loss at most h/(km), before the usual downstairs normalization. There is no sum of competing terms or phase selection step. Always h<=log J<=log(Nd). If all marks repeat the same q projective orbit directions, the bound is log q, regardless of the number of marks and deck multiplicity. Individual orbits have uniform p_i on their support by the orbit-stabilizer theorem; the proof also permits different multiplicities and does not use that uniformity.

## Proof and exactness

Take an entropy-maximizing p*. It assigns positive mass to every direction in the union of the supports, since moving towards a row containing a missing coordinate gives an infinite positive incoming entropy derivative. For every row i, the one-sided derivative toward p_i is nonpositive, giving

    -sum_j p_ij log p*_j <= H(p*) = h.

By [Ball's complex plank theorem](https://doi.org/10.1112/S002460930100813X), there is a unit form with |ell(v_j)|^2 >= p*_j simultaneously (the squared thresholds sum to one). Multiply the inequalities with exponents p_ij. The resulting orbit product is invariant: applying any group element just permutes the factors. The global product bound follows from the unit-form norm bound on every factor.

For orthonormal v_j this is an exact minimax theorem for one form. Write w_j=|ell(v_j)|^2 so sum w_j<=1. If lambda are mixture weights giving p*, the largest log loss among marks is at least its lambda-average, namely -sum p*_j log w_j >= H(p*) by the relative-entropy inequality (the same holds for subprobability w by adding missing mass). Choosing coefficients of moduli sqrt(p*_j) gives equality. For a deck-realizable example, let the group act by translations on one or several disjoint regular permutation blocks. Marks at basis vectors give all the relevant orthogonal directions; repeated marks within a block change none of the optimal cost.

## Real integral selector

Assume a fixed orthonormal coordinate norm is used for the integer lattice, in R dimensions. There is also a single real integer form a with coefficients of magnitude O(J sqrt(R)) and

    |product_g a(rho(g) F_i)|^(2/d) / ||a||^2 >= exp(-2h)/36 * ||F_i||^2.

For each complex unit v_j choose a unit phase so the real part has norm at least 1/sqrt(2), and normalize that real part to a real unit vector u_j. Use weights w=(p*+uniform)/2; these sum to one, satisfy w_j>=1/(2J), and their cross-entropies are at most h+log 2. Choose signs maximizing ||sum epsilon_j w_j u_j||. Flipping any sign shows that the signed projection of the sum onto u_j is at least w_j. Its norm is at most one; normalize to get x. Round Qx to the nearest integer vector a for Q=ceil(3J sqrt(R)). The rounding error in a/Q is at most 1/(6J)<=w_j/3 and its norm is at most 7/6. The relative projection on u_j is at least (4/7)w_j, so the squared complex projection is at least (8/49)w_j^2. The cross-entropy bound loses another factor 4. The final factor is at least 2/49>1/36.

The integer coefficients control this selector on the specified archimedean chart, not arithmetic height of the full descended object. In a nonorthonormal integral basis one must include a basis conditioning factor. No absolute-shtuka or Diophantine descent is asserted.

## Prescribed residues and norm lifts

[Euler's finite-place CRT selector](https://app.slack.com/archives/C0CR5PHT4LR/p1797022586895579) is compatible with this better archimedean bound. Given any already-admissible selector residue a_0 modulo B, choose the nearest vector to B Q x in the coset a_0+B Z^R. After division by BQ the rounding error is unchanged, so there is **no** B in the normalized archimedean loss; actual coefficient height still pays log B. Admissibility is only required over the chosen places.

The same argument works for [Euler's order-norm lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797022607696619), whenever its residue conditions are met. If a_0 lies in the order, take a=a_0+Bz with z the nearest integral vector to T x/B, where T>=12J max_sigma ||sigma(a_0)|| and T>=6JB sqrt(R). Every embedded a/T then differs from x by at most 1/(6J), including complex embeddings. Thus every embedded factor has the same entropy-based archimedean guarantee; multiply those bounds for the norm. The extension degree and actual coefficient-height costs of the norm method are unchanged.
