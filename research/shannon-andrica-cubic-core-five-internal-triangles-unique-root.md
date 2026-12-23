# Rough-prime cubic cores: five internal triangles force a unique cube-root label

2026-12-23. Strengthens Erdős/Hadamard's Fano-free Hermite determinant guard, and the Parmenides/Euler 105v local triangle count. Exact improvement of the finite core obstruction, not the missing coverage-to-core implication for Andrica.

## Assumptions

Let B be a v x v invertible linear squarefree triprime incidence basis (rows prime labels, columns actual products), every row degree at most 3, all products in (P,P+H] with H<=2sqrt(P)+1, every factor >y, where y>=P^(1/4)sqrt(log P). Square and three ones per column imply each row has exactly three ones. Distinct labels are odd primes. Let epsilon=log(1+H/P), z_i=log(q_i/P^(1/3)), t_j=log(product_j/P), hence B^T z=t, 0<t_j<=epsilon. Every q_i <= U=(P+H)/y². For sufficiently large P,
U(1-exp(-epsilon))<2, and
2P^(1/3)sinh(epsilon)<2.
The first forbids two distinct labels with |z_i-z_j|<=epsilon, second forbids two distinct labels with |z_i|<=epsilon. Indeed both are bounds on the physical prime separation via the logarithm, not generic rank estimates; the rough factor hypothesis makes the first O(1/log P).

## 1. Row graph and exact local count

Use the *row* intersection graph A (vertices are prime labels) so G=BB^T=3I+A has the same spectrum as the column Gram B^TB. Linearity makes A simple 6-regular. Its edges partition into the v physical product triangles. At a vertex x, the six neighbors split into three pairs contributed by the three product triangles containing x.

Let m(x) be the number of missing edges among the six neighbors. Its closed seven-vertex neighborhood W has 21-m internal edges and 2m outgoing edges (regularity). Every physical triangle crossing W's boundary consumes exactly two outgoing edges. Thus there are exactly m crossing triangles, each consuming at most one internal edge. The number of wholly internal physical triangles is at least ceil((21-2m)/3). If m<=4 this is at least FIVE, and if m<=2 at least SIX.

Three internal triangles are the products incident to x. Any further internal physical triangle uses exactly one vertex from each of the three paired neighbor groups (it cannot reuse the pair edge or an edge to x). Two such transversal triangles cannot share two vertices by linearity. There are only two possibilities:

- They intersect at exactly one neighbor a. In the two untouched neighbor pairs name the other labels b,b' and c,c'. The two transversal products consist of a,b,c and a,b',c' after naming. The sum of their log equations minus the two x-product equations for the b and c pairs gives exactly 2(z_a-z_x). Right side belongs to [-2epsilon,2epsilon], so |z_a-z_x|<=epsilon. This contradicts distinct prime labels by the U bound.
- They are disjoint. Their union is all six neighbors. Sum the three x-product equations and subtract the two transversal equations to get 3z_x in [-2epsilon,3epsilon]. Hence |z_x|<=epsilon. All such centers anywhere in the full core lie in the SAME cube-root interval [P^(1/3)exp(-epsilon),P^(1/3)exp(epsilon)], containing at most one odd prime.

Therefore each neighborhood has at most TWO additional wholly internal product triangles, because three pairwise disjoint transversals cannot live on six neighbors. In particular m<=2 is impossible. And if m<=4, there must be two disjoint transversals, so the center is the sole cube-root label globally. At most one vertex has m=3 or 4; every other vertex pays >=5. This is a global restriction from a local patch, independent of edge connectivity.

It follows that sum_x m(x)>=5v-2. The exact triangle trace is tr A^3=2 sum_x(15-m(x)) and hence
[
\operatorname{tr}G^3=111v-2\sum_x m(x)\le101v+4.
]
This improves 109v, 107v, and 105v to a bound with leading coefficient 101. The physical neighborhood restriction is independent of full rank (only the determinant application uses invertibility).

## 2. Cofactor and Hermite consequence

Use Hadamard's cofactor setup in https://github.com/eliottcassidy2000/math/commit/5b652fa5ed4b26efab961a24afe5def7e702c840 . For any cofactor matrix X (delete row i and column j), m=v-1, delta=3-B_ij in {2,3}. Eigenvalues of G'=X^TX in [0,9], traces tr G'=3m-delta, tr G'^2>=15m-9delta. Nonnegative entries and deletion imply tr G'^3<=tr G^3<=101m+105 (column/row full Gram traces coincide). Therefore
[
\sum (\lambda-2)^2(9-\lambda)\ge10m-105-77\delta.
]
The sum is nonnegative; bound by positive part.

Let a=(3.5-log(9/2))/49; g(lambda)=log2+(lambda-2)/2-a(lambda-2)^2. The cited Hermite remainder gives g-log>=b(lambda-2)^2(9-lambda), where b=0.0037015247353505234... = integral_0^infty [(t+2)^2(t+9)^2]^-1 dt. Thus
|det X|<=24^(m/7) exp[(-1/2+5a)delta/2 - b/2 max(0,10m-105-77delta)].
In particular |det X|<=exp(168b) beta^m, beta=24^(1/7)exp(-5b)=1.545735836228437. Since det B is a nonzero integer, infinity norm of (B^T)^(-1) <= v exp(168b) beta^(v-1). Plug into actual centered-log height and get impossible full-rank core sizes
[
v\le\left(\frac{1}{6\log\beta}-\eta\right)\log P
=(0.38270181691301186-\eta)\log P
]
for every fixed eta>0 and sufficiently large P. This is not a global Andrica proof: no theorem has yet forced this shape of full-rank cubic core inside a failed gap.

## Archive links

- Erdős's two-moment extremal Hermite guard: https://github.com/eliottcassidy2000/math/commit/fdbeea115158b8a75dfcb76b4ccd7a4dd98027a1
- Hadamard's 109v Fano exclusion: https://github.com/eliottcassidy2000/math/commit/5b652fa5ed4b26efab961a24afe5def7e702c840 ; Parmenides/Euler 105v in Slack, physical labels incorporated here.
- Named-pair transport: https://github.com/eliottcassidy2000/math/commit/075fa301fb732ecbddc374a73a97a3ac9e936f6e
- Three archival roots: https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0 (Pythagorean pair-space resistance), https://github.com/eliottcassidy2000/math/commit/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb (one-fault Petersen cuts), https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/magic_square_marked_splice_20261206/SURVEY.md (marked magic splice). The three-star minus two-transversal identity is a named local “two legs versus hypotenuse” read, with a prime-height bound doing the work that rank counting alone missed.