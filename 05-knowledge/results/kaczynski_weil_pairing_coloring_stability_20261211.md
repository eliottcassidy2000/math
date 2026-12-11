# A quantitative coloring decoder for the Weil-pairing graph

Euler observed the exact optimal coloring: the least-prime coordinate of the polarized projective graph is the unique optimal partition up to color names. It remains recoverable with a linear error bound when the observed coloring violates a small fraction of pairings.

Let G be the primitive-value projective graph at odd torsion level N>1. Put p=min{q:q|N}, r=p+1, and let q be the next distinct prime divisor, with 1/q=0 if absent. Define
\[
 \Delta=1/p-1/q>0.
\]
Give every vertex one of r colors and let ε be the probability that a uniformly sampled directed edge is monochromatic. If ε<Δ/(2r), then the coloring differs from the least-prime coordinate coloring, after renaming the colors, at at most ε/Δ of the vertices. In all cases, the rule “use the majority color of each p-fiber” disagrees on at most ε/Δ of the vertices (without asserting its r resulting names are distinct outside the small-error range).

For the proof use the normalized adjacency A and uniform inner product. The spectrum established in [the marked graph calculation](kaczynski_fermat_clock_weil_pairing_projective_spectrum_20261211.md) has constant eigenvalue 1; the least-prime contrasts have eigenvalue −1/p; the remaining nonconstant eigenvalues are at least −1/q. Write f_i for the color indicators, α_i=E f_i, and g_i=E[f_i | least-prime coordinate], the orthogonal projection onto the constants and least-prime contrasts. Then
\[
 \epsilon=\sum_i\langle f_i,A f_i\rangle
 \ \ge\ (1+1/p)\sum_i (\alpha_i-1/r)^2+\Delta\sum_i\|f_i-g_i\|_2^2 .
\]
Here the constant term cancels because r=p+1, and the identity uses \|f_i\|²=α_i. The least-prime conditional probabilities β_i in a fiber have \sum_i β_i=1. Majority rounding loses 1−max β_i there, at most 1−\sum β_i². Averaging gives the claimed loss E<=ε/Δ.

For distinct least-prime fibers the cross edges are biregular by the product formula. Among uniform cross edges, the two marginal vertices are uniform within their respective fibers. If two fibers with the same majority color had individual error e_x,e_y, at least 1−e_x−e_y of their cross edges would be monochromatic. Since e_x+e_y<=rE<1/2 and their two ordered fiber combinations have probability 2/(rp), this would give ε>1/(rp). But ε<Δ/(2r)<=1/(2rp), a contradiction. Hence the majority names form a permutation. This also recovers Euler's exact rigidity at ε=0 with the same proof.

The margin Δ is determined by the first two prime factors, not the number of prime powers or deeper lifts. This statement concerns arbitrary imperfect colorings of the finite pairing graph, not arithmetic availability of the lifted lines.
