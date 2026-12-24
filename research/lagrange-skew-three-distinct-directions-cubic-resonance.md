# The distinct-direction skew cubic is a two-level signed-resonance test

Let G have odd order n, let S be a uniform skew set, and let X_d=|S∩(S+d)|−(n−3)/4. For three distinct nonzero directions modulo sign,

    E[X_d X_e X_f] = (n−7)/8   if some ±d±e±f=0,
                     −1/2     otherwise.

Unlike the [complete-graph covariance](https://github.com/eliottcassidy2000/each-problem/commit/897182082a3b574c053f7cd62dba1abd34bcc26c), the cubic distinguishes additive resonance. In particular at n=7 the resonant value is zero, not the nonresonant value.

## Proof

By the signed incidence identity, the mixed moment of the doubled centered reads is the signed count of triangles on three distinct nonzero antipodal site classes, with one edge of each named color d,e,f. The sign is the product of its three Walsh coefficient signs. This follows because three spin-edge products have nonzero expectation exactly when they form a triangle. An edge of color d between two site classes has exactly one of its difference and sum labels equal to [d].

Traverse the triangle in edge order d,e,f. Its starting vertex class is the intersection of the f-edge and d-edge. Pick its signed lift x so the first difference step is d. Then there are unique lifted steps d,E,F, where E=±e and F=±f, and the three lifted physical sites are x,x+d,x+d+E. Each edge whose difference label is unavailable requires switching the sign of its next lifted representative; hence the final lift is +x for a positive triangle and −x for a negative triangle. Conversely any such lift with the three site classes distinct and nonzero gives exactly one triangle. Distinct colors ensure the chosen traversal and the initial sign are unique.

For a positive triangle the condition is d+E+F=0. There is at most one such sign pair: two solutions would force one direction zero or two equal modulo sign. When it exists, exclude exactly six starting x: the three zero-site positions and the three positions at which a pair becomes antipodal. In terms of the translates 0,d,d+E, these are the negatives of the three sites and of their three pairwise midpoints. The midpoints are distinct by invertibility of 2. None is a site: a midpoint meeting the third site would make two colors equal modulo sign. Thus the positive count is n−6 in the resonant case and zero otherwise.

For a negative triangle the unique start is x=−(d+E+F)/2 for each of the four sign pairs. Physical equalities would force a direction zero. Antipodal collisions would force respectively E+F=0, F=0, or d−F=0, all excluded. A zero site occurs exactly when one of d+E+F, d−E−F, d+E−F vanishes. If there is no signed resonance all four choices survive. If the unique resonant pair is (E₀,F₀), the three exclusions are (E₀,F₀), (−E₀,−F₀), (E₀,−F₀). Hence exactly one negative triangle survives. Subtract negative from positive and divide by eight.

Checked the signed lift enumeration against a direct antipodal Walsh-triangle bank for 571 triples in cyclic orders 7,9,11,13,15,17,21 and the products C3×C3, C3×C5, C3×C3×C3. The full joint law and homology remain separate.

The [Plasma affine-entropy caveats](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L507-L554) distinguish predetermined coefficients from a data-dependent cancellation and positive entropy from stronger source hypotheses. Here the three directions are named before sampling. This note does not transfer to data-chosen directions or to Collatz convergence.
