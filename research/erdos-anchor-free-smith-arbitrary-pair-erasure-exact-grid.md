# Arbitrary pair erasures: exact uniqueness and denominator tests

Keep the same graph \(G\) of named site-pair comparisons at every degree in the [anchor-free all-but-one model](https://github.com/eliottcassidy2000/math/blob/997e5632ed6807e23a08ff63646519c7fd344d31/research/erdos-higher-full-ramification-hypergraph-fractional-covers.md#integer-scope-update-from-the-seminar). Let \(D\ge2\), \(A=J-I\) on \(D+1\) channels, and \(u\) be the integer vector of half quotas after clearing the input denominators. Assume \(U=\sum_d u_d\) is coprime to \(D\), and the old site solution \(A^{-1}u\) and its site dual are strictly positive, as in the narrow prime construction. For attainment on the stated grid, take the same width small enough that each coordinate of \(A^{-1}u\) is at least \(D\).

The [fractional perfect matching condition](https://github.com/eliottcassidy2000/math/blob/484818cfbb73d008cb03a81f3c3a36071f12033b/research/littlewood-erdos935-pair-erasure-matching-threshold.md) says exactly when the old bound survives these deletions. Assuming it does, there are two more exact tests:

1. The old optimal allocation is unique iff every nonempty independent set \(S\) has \(|N(S)|>|S|\).
2. The least common denominator is \(D/\gcd(D,2)\) if \(G\) has an independent set of size \(k/2\), and \(D\) otherwise.

Thus a loss of uniqueness need not lower the denominator. This extends the [single-pair thresholds](https://github.com/eliottcassidy2000/math/blob/3ac65d88c60d8345ea210e221a9e64ecd8a6e1c3/research/erdos-anchor-free-smith-denominator-one-pair-erasure.md) in the common-graph regime.

## Optimal deviations and strict Hall

Fix any fractional perfect matching of \(G\). Its positive-weight edges must be tight at **every** degree in **every** optimum, since all the site dual prices are strictly positive. Write the degree-\(d\) load deviation from \(u_d\) as \(\delta_i\). Then \(\delta_i+\delta_j\ge0\) on all retained edges and equality holds on each matching-support edge.

If \(\delta\) is nonzero, take the set \(S\) of negative vertices and \(P\) of positive vertices. A positive-weight edge touching a nonzero vertex has one endpoint in each of \(S,P\). All vertices have weighted matching degree one, so \(|S|=|P|\); each vertex in \(P\) has such a neighbor in \(S\). Conversely any neighbor of \(S\) is positive by the inequality. Thus \(S\) is independent, nonempty, and \(N(S)=P\) with equal cardinality.

Conversely, given a nonempty independent \(S\) with \(|N(S)|=|S|\), take deviation \(-\varepsilon\) on \(S\), \(+\varepsilon\) on \(N(S)\) and zero outside them in one degree. The edge inequalities hold. The total load in that degree is unchanged, so the objective is unchanged because \(c^\top x=\eta^\top A x\) for the fixed site dual \(\eta\). Small \(\varepsilon>0\) keeps every channel mass nonnegative. Fractional perfect matchability already implies ordinary Hall \(|N(S)|\ge|S|\) on independent sets, proving the uniqueness criterion.

## Exact grid

For any optimum on a denominator-\(q\) grid, every site load total \(W_i=\sum_d (A x_i)_d\) satisfies \(qW_i\equiv0\bmod D\). A positive matching edge has \(W_i+W_j=2U\), so \(D\mid2qU\). This forces \(q\) to be a multiple of \(D/\gcd(D,2)\).

If \(D\nmid q\), no vertex can have \(W_i=U\). Apply the preceding sign argument to the **summed** deviations \(W_i-U\): their negative set is independent and has size \(k/2\), since all vertices are nonzero and the two signs have equal cardinality. So without a half-size independent set, no improvement over the old denominator is possible.

Conversely, with an independent set \(S\) of size \(k/2\), its neighborhood is the full complement by Hall. Shift just one degree down on \(S\) and up on its complement by the least nonnegative residue \(t\equiv U\bmod D\). This preserves the optimum by the preceding construction and is nonnegative after applying \(A^{-1}\), since \(t<D\) and the original mass margin is at least \(D\). The two resulting integral load vectors have sums \(0\) and \(2U\bmod D\); hence \(A^{-1}=J/D-I\) gives exactly the common denominator \(D/\gcd(D,2)\).

## Sharp deletion cost for changing the grid

For even \(D\) and even \(k\), the fewest deletions from \(K_k\) that **preserve the LP value but halve the denominator** are exactly \(\binom{k/2}{2}\). Necessity is the internal edge count of the half-size independent set; deleting exactly those edges suffices because all cross edges remain for a perfect matching. For odd \(k\) or odd \(D\) there is no such deletion pattern.

Separately, the fewest deletions that preserve the value but destroy **uniqueness** are the minimum of \(\binom{s}{2}+s(k-2s)\) over \(1\le s\le\lfloor k/2\rfloor\) with \(k-2s\ne1\). Indeed, the strict-Hall witness forces those deletions and saturates its neighbors under a fractional perfect matching, so a sole leftover vertex is impossible. The remaining deletion pattern is attained using a perfect matching from \(S\) to \(N(S)\) and the residual clique's fractional perfect matching if nonempty. For example at eight sites six deletions can destroy uniqueness by isolating the neighbors of a singleton, independently of the six deletions that make a four-site independent shore and halve an even grid. For a value-preserving nonunique example with unchanged grid even at even \(D\), keep \(K_5\) on sites 2 through 6 and just the edge 1–2 from site 1. The edge 1–2 and a fractional matching of the residual \(K_4\) preserve the value, \(\{1\}\) is a tight Hall set, and the independence number is two, less than three.

This classifies the comparison LP under a common deletion pattern. It supplies neither integer starts nor an all-start bound for Erdős #935.
