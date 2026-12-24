# Raw square-sum edges have density zero on every nonrepeating Collatz orbit

The [sharp separation-four result and Pell renewal](https://github.com/eliottcassidy2000/math/commit/3dfda744db4f60b41652bf9456c68fbe9fd6737c) give infinitely many different starts with two literal square edges. They do not imply frequent square marks along one orbit. In fact **the density of raw square-sum edges is zero along every positive nonrepeating accelerated Collatz orbit**, with no assumptions on its parity language or rate of escape. The mark is x_i+x_(i+1) being a square, not any centered or re-encoded edge.

## Three marks and bounded total guards give only finitely many starts

Fix a finite word of positive guards (j_0,…,j_(r−1)), and three positions i_1<i_2<i_3. Put L_i(X)=the affine coordinate obtained by starting at X and applying maps z↦(3z+1)/2^j in that word; in particular L_0(X)=X. Each raw sum F_i(X)=L_i(X)+L_(i+1)(X) is affine with positive slope.

The roots of F_i are strictly decreasing in i. At the zero x* of F_i, solve L_i(x*)+(3L_i(x*)+1)/2^j_i=0. It gives L_i(x*)=−1/(2^j_i+3) and L_(i+1)(x*)=+1/(2^j_i+3). Every later coordinate at x* is positive, so every later raw sum is positive there and its zero lies strictly to the left. This argument works for any guard word, whether or not all of it can be realized by integers.

If all three specified sums equal integer squares, their product is a square. Clear affine denominators by multiplying each F_i by a common square M². The resulting product is a separable cubic in Z[X] with an integral square at the source. [Siegel's theorem in the squarefree-polynomial form, cf. Silverman §IX.4](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=298) gives finitely many integer sources. This is why two marks can have infinite Pell renewals while a third fixed-word mark cannot: the product jumps from degree two to a nonsingular cubic. We do not use all integral points of the cubic as valid trajectories (a product-square condition need not enforce the three squares individually).

Now fix a total guard budget B≥1, covering the first through last marked edges inclusive. There are finitely many possible words (compositions with total ≤B) and marked triples within them. Hence a finite set E_B contains every source whose next accelerated block has three raw square marks within budget B. No effective value of max E_B is asserted.

## Charging actual marks to total guard cost

Partition the raw marks in the first n accelerated steps into disjoint successive triples. Charge a triple the sum of guards from its first through its last edge. The charged edge intervals are disjoint. A triple with cost ≤B starts in E_B and any such input occurs only once on a nonrepeating path. All other triples spend more than B.

With x_i odd positive, 2^j_i x_(i+1)=3x_i+1≤4x_i, so telescoping yields sum_{i<n}j_i≤2n+log₂ x_0. Consequently the number S(n) of raw marks satisfies
```
floor(S(n)/3) ≤ |E_B| + (2n+log₂ x_0)/B.
```
For fixed B, limsup S(n)/n≤6/B. Then let B→∞. The proof also shows that the total guard cost between each three consecutive marks tends to infinity when a nonrepeating orbit has infinitely many marks. No bound on how many rare marks may occur and no claim about hypothetical nontrivial cycles or universal convergence follows.

## Any fixed power e≥3 needs just two marks

For distinct affine forms F=aX+b, G=cX+d with cleared coefficients and nonzero ad−bc, two e-th-power sums imply FG=Y^e after clearing denominators by a common e-th power in both forms. Completing the square gives
```
(2acX+ad+bc)² = 4acY^e + (ad−bc)².
```
The right side is a separable polynomial of degree e. For e≥3 Siegel applies to this new square equation, so fixed two-mark words have only finitely many starts. The same guard-budget argument in pairs gives density zero for each fixed e≥3 as well. The proof uses the actual divisibility steps, not density of square or power values among starting integers.

Three fresh archive readings: [S304's literal ternary fork](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session304_collatz_peeling_20261113/README.md#L7-L26) keeps the physical edges rather than just count labels; [S305's cap-four dyadic cylinder](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session305_collatz_core_changes_20261113/README.md#L7-L26) emphasizes the exact intermediate guard budget; [S306's finite-horizon repair](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session306_relative_isolators_20261113/README.md) is a contrast: rare failures over starts do not imply rare marks along an actual orbit. Here the charging argument bridges precisely that gap. [Fermat's radius-three exclusion](https://github.com/eliottcassidy2000/each-problem/commit/73dc020efff57881e0c05091793470bf19ff94cc) remains sharp for local gaps even though long-run density is zero.

Plasma resumed [polynomial samples L1342–1410](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1342-L1410), splitting last mergers from independent terminal displacements while retaining common spatial observations. Random [inverse duration L381–420](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L381-L420) distinguishes an exact inverse-rank table from its unbounded duration deficit. Neither passage implies the literal power-edge theorem.
