# A mixed excursion erases sign but leaves an exactly priced partner bias

The [clean-parity mode](https://github.com/eliottcassidy2000/abstract-structures/blob/14e2610090ef6ce9d5b085b5f79b461fdf3de166/marked-matching-walk/clean-parity-exact-hidden-mode.md) shows that any mixed excursion makes the clean return parity fair. On the [nine-clock's retained arithmetic shores](https://github.com/eliottcassidy2000/math/blob/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93/research/fus-two-shore-matching-nine-clock-joint-law.md), the actual return permutation is nevertheless biased, with an exact alternating term.

Start at a clean permutation σ. Condition on an excursion containing exactly ell≥1 mixed states before it next hits clean. For the relative return permutation g, write F(g) for the number of fixed labels and
```
rho_ell = (1/2)(−1/2)^(ell−1).
```
Then the entire law is
```
Pr(g | ell) = (1 + 2 rho_ell (F(g)−1))/6 .
```
Thus sign is exactly fair at every duration, but the permutation is never uniform at any finite duration. Its total-variation distance from uniform is exactly (2/3)|rho_ell|=2^(1−ell)/3. In fact **one named partner** is enough for the optimal test of return versus uniform: the single yes/no read that a specified initial pair is retained has probability 1/3+(2/3)rho_ell. Its separation from uniform already equals the full total-variation distance. It does not reconstruct the return permutation.

## Proof from the rectangular seam

Let C(σ,(i,j))=1_{σ(i)=j}, and R the rook adjacency matrix on the nine mixed cells. Given entry into mixed and the number ell of mixed states, the first mixed choice is uniform among the three neighbors, then each of ell−1 mixed steps uniform among four neighbors, and the terminal clean will be uniform among two neighbors. Conditioning does not bias the choices because mixed and clean transition degrees are constant on each side. So the conditional clean kernel is
```
C (R/4)^(ell−1) C^T / 6.
```
The normalized rook action R/4 has eigenvalue 1 on constants, 1/4 on row/column contrasts (killed by C), and −1/2 on the four-dimensional interaction space. On the clean side CC^T=3I+A_(K3,3), whose eigenspaces are constants (6), parity (0), and the four-dimensional remaining space (3). Thus the clean kernel is the uniform projection plus rho_ell times the orthogonal projection onto that third space. For rows σ,τ, this latter projection is (F(σ^(-1)τ)−1)/3: it is I minus the constant and parity projectors, and checking identity, transposition, and 3-cycle gives entries 2/3,0,−1/3. This proves the law. Positive and negative deviations from uniform are all on the identity and the two 3-cycles, respectively, with roles reversed for negative rho. A specified fixed-point event contains the identity and one zero-deviation transposition, and so reads the entire TV gap.

Without conditioning on duration, ell has geometric distribution (1/3)(2/3)^(ell−1) once the first step went mixed. Therefore E[rho_ell]=1/8 and the deconditioned excursion kernel has distance 1/12 from uniform. The clean-to-clean embedded chain, including direct clean switches as non-excursions, has eigenvalues 1,−1/2,1/16 on the same three spaces: the direct uniform transposition step has eigenvalues 1,−1,0, and its mixture weight is 1/2. Independent consecutive excursions with prescribed lengths multiply their rho's on the third space. This gives exact conditional decay rather than inferring mixing from a fair sign.

A second view starts at one named mixed cell (i,j). If it makes l more mixed switches and then returns to clean, the conditional terminal law is
```
1/6 + (−1/2)^l (1_{τ(i)=j}/2 − 1/6).
```
Indeed the row/column contrasts again die under Cᵀ, leaving only the constant and the four-dimensional interaction modes. In this view the retained-pair label is sufficient to express the whole bias.

For arbitrary m, an excursion with just one mixed state already gives a similar distinction: choose two clean pairs uniformly, turn them into one internal pair on each shore, and return by keeping or exchanging the two partners with equal chances. Parity is fair at once, but each named original pair survives with probability 1−1/m, versus 1/m under uniform. This uses no assumption about the longer mixed excursions on larger carriers.

Archive comparisons: [characteristic-three Frobenius fibers](https://github.com/eliottcassidy2000/math/blob/395c1ea9dd78612791420ae73949714d3e58871b/research/berggren-characteristic-three-exact-frobenius-fibers.md) keep a finer signed count than a single symmetry flag; [ranked Gilbreath collar](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md) keeps boundary transfer on the actual origins; [mixed-center binary ranks](https://github.com/eliottcassidy2000/math/blob/4da992b5686131aa4a1d7244b0f06dda2679c167/research/rule90-mixed-center-binary-one-transition-rank.md) distinguish a surviving marked direction from a collapsed sign. These analogies do not claim any arithmetic equidistribution or global height consequence.
