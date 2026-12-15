# A second chirality peak at five: extremal polyominoes, and the hull's Bernoulli coefficient

The owner pointed to [Kurz's thesis and update](https://arxiv.org/html/2612.18485v1). The archived exact comparison already distinguishes [the tournament peak, the two pi/factorial weights, and the MRB term peak](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md). Kurz supplies a genuinely new example: the ratio of reflection-fixed classes to reflection pairs for **maximum-convex-hull polyominoes** also peaks at size five, on its nontrivial domain. Its peak is 3/2, not the tournament ratio 4. The polycube hull formula additionally exposes a normalized Bernoulli correction of −1/12.

## Exact chirality counts

Quotient by translation and rotations first. Reflection of the plane acts on those one-sided classes. A fixed point is achiral; a two-cycle is a mirror pair. Let A(n) count the fixed classes among the *area-maximizing* n-cell shapes. Let F(n) be Kurz's free-class count for the same extremal family (rotations and reflections already quotiented). Then the pair count is F(n)−A(n).

Kurz's extremal classification ([§3, Lemma 3.1 and Theorem 2](https://arxiv.org/html/2612.18485v1)) gives balanced bounding sides a=floor((n+1)/2), b=floor((n+2)/2). The two forms are a full horizontal trunk with a full transverse column (possibly an L or T), or a trunk with two opposite arms at *different* columns. The second form is chiral: the vertical reflection could only fix the two different arm columns individually (impossible); the horizontal reflection would have to swap them while keeping their columns, again impossible. For a square, a diagonal reflection would take the unique full trunk direction to the other direction, where no full strip exists. This uses n≥4, where the bounding sides are at least two.

For the cross form fix the bounding rectangle, and label the trunk row and the transverse column. For a nonsquare, rotation acts by the half-turn, and twisted Burnside gives half the sum of the two reflection fixed counts. These counts are b if a is odd, else zero, and a if b is odd, else zero. For a square of side l, each diagonal fixes l crosses and each axis fixes l more if l is odd. Divide the sum by four. Consequently
```
n mod 4             0         1           2           3
A(n)                n/4       (n+1)/2     (n+2)/4     (n+1)/4
```
The formula concerns n≥4. At n=4 the split (fixed,pairs) is (1,2); at 5 it is **(3,2)**; at 6 it is (2,9); at 7 it is (2,7). Direct checks at n=4–8 agree with Kurz's free-class count and the chirality split. For n≥8, Kurz's four polynomial cases give F(n)≥n²(n−2)/32≥n+1≥2A(n). Thus no such n has ratio above 1, proving the unique peak at five. This is an exact structural parallel to tournament converse, not an equivalence of shape and tournament isomorphism. Also, all pentominoes (without the hull restriction) give six fixed classes and six reflection pairs, while all five-tournament classes give eight fixed classes and two converse pairs. The common count of 12 after different quotients does not transport an involution.

## How the hull's discrete correction produces −1/12

By [Kurz's exact d-dimensional polycube volume bound](https://arxiv.org/html/2612.18485v1), the maximum is H=∑_(k=0)^d e_k(a_1,…,a_d)/k!, with the d arm extensions a_j balanced and ∑a_j=N−1 for N cells. Put x=(N−1)/d and r=(N−1) mod d. At the equal *real* allocation the corresponding value is H_real=∑binom(d,k)x^k/k!. Write a_j=x+δ_j. Then ∑δ=0 and
```
∑δ_j² = r(d−r)/d,    e₂(δ)=−r(d−r)/(2d).
```
Expanding the elementary symmetric polynomials gives, for each residue r, a polynomial in x. The coefficient of x^(d−2) in d!·(H−H_real) is exactly −r(d−r)/(2d). Indeed the first-order term vanishes, and only the highest summand e_d can contribute at that degree. For d=2 this is the **whole** difference after division by d!, not just its leading term.

Average the coefficient over the d residues:
```
(1/d) ∑_(r=0)^(d−1) [−r(d−r)/(2d)] = −(d−1/d)/12.
```
So dividing by the geometric normalization d−1/d gives precisely −1/12. Pointwise the coefficient is (d/2)[B₂(r/d)−1/6]; the average is the elementary Bernoulli distribution identity. This is the same B₂ that yields ζ(−1), not an identification of polycubes with the modular group. For d=5 the unaveraged coefficients are 0, −2/5, −3/5, −3/5, −2/5, and the 5! normalizer is 120. The [level-five modular calculation](https://github.com/eliottcassidy2000/math/blob/eccbffdc35d62cd4ecd298fa44e8899b3da495f6/research/weil-sixty-berggren-p-power-modular-genus-and-rational-moore.md) instead uses index 60 in PSL and rational Euler characteristic −1/12 in SL.

These are separate mechanisms even where they meet: Euclidean balls use Gamma(n/2+1), Kurz's simplex coefficients use k!, and the literal shifted factorial π^(n/2)/(n−2)! normalizes to a Poisson law and peaks at n=3 rather than n=5.
