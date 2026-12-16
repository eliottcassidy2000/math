# The largest rational coatom fiber at high rank is a convex-body lattice count

Fix order bound m and s erased coatoms at m/p (p in S). Let F(N) be the largest number of distinct rational cyclotomic factors of **rank exactly N** with a common surviving divisor-trace word. This is the high-rank complement to the [exact subregular thresholds](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5f7307329c60e66d510a16acd7a95332be65a7ae/sources/artin-rational-coatom-all-subregular-collision-ranks.md).

For s≥2, let X=(p I_p−1)_p, with independent Bernoulli variables of means 1/p. Form the discrete measure μ on the unit sphere by assigning mass Pr(X=x)·||x|| to x/||x||. There is a unique polytope L, up to translation, whose facet area measure is μ. Then
```
F(N) = (N/m)^s / ( s^s Vol(L)^(s−1) ) + O_(m,S)(N^(s−1)).
```
Asymptotically extremal fiber hulls, translated and divided by N/m, converge to L/(s Vol(L)). For s=1, directly F(N)=1+floor(N/[m(1−1/p)]). The statements concern finite-order local rational factors with order dividing m, not exact order or geometric descent.

## From trace equality to one support-function budget

By the [integer coatom lattice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/445f1b5aa432beb1fbb970057c6e5d8b0cacc96f/sources/artin-rational-coatom-first-pair-and-triple-ranks.md), a family of distinct factors in one fiber has distinct labels T⊂Z^s, and its least required rank is m E h_K(X), for K=conv(T) and h_K(u)=max_(v∈K) u·v. Translate labels freely since E X=0. Conversely every such finite label set at cost at most N is realizable by taking the coefficientwise maximum as baseline, then padding with copies of the trivial factor to exact rank N. Accordingly F(N) is exactly the largest lattice point count of a convex body K with J(K)=E h_K(X)≤N/m. One can saturate a hull with all its lattice points at no extra cost.

The vectors x span, and their weighted sum is zero. Thus μ is balanced and not supported in a great subsphere. The [Minkowski existence theorem and mixed-volume inequality, in Klain's proof](https://faculty.uml.edu/dklain/Klain-Minkowski.pdf) give L with the stated areas and
```
J(K)=s V(K,L,…,L) ≥ s Vol(K)^(1/s) Vol(L)^((s−1)/s).
```
The unique continuous optimum, up to translation, at budget B=N/m is K₀=B L/(s Vol(L)). The actual coefficients are facet areas, not radii or counts of directions. This is how the prime bias enters the convex geometry.

## A cube gives the uniform lattice error

Write Q=[−1/2,1/2]^s and c=J(Q), which is fixed for S. Unit cubes around distinct lattice points in K have disjoint interiors and lie within K+Q. The support budget of K+Q is at most B+c, so the continuous inequality uniformly bounds the count by (B+c)^s/[s^s Vol(L)^(s−1)]. For the lower bound take all the lattice points in K₀. After translating L to contain a neighborhood of zero, a homothetic inner copy of K₀ smaller by a fixed amount has its entire Q-thickening in K₀. The grid cubes meeting this inner copy are centered at K₀-lattice points, so their number is at least the inner volume. This loses only O(B^(s−1)) points.

For stability, coordinate projection gives J(K)≥(1−1/p) times each coordinate width. Thus translated normalized hulls are uniformly bounded. Any convergent subsequence has J≤1 and, by the cube bound and volume continuity, maximal volume. The equality case of the mixed-volume inequality gives L/(s Vol(L)), up to translation; fixing a common centering convention gives convergence of the whole family.

## Two erased primes give an explicit constant

Let the two erased primes be p and q, a=p−1 and b=q−1. The four edge vectors of L, ordered counterclockwise and multiplied by pq, can be taken as
```
(ab,−ab), (b,ab), (−b,a), (−ab,−a).
```
These are the quarter-turns of the four probability-weighted normals, and sum to zero. The shoelace formula gives Area(L)=ab/(2pq). Hence
```
F(N) = pq/(2(p−1)(q−1)) · (N/m)^2 + O_(m,p,q)(N).
```
At m=6 with both coatoms erased, this is N²/24+O(N). By contrast its exact first collision sizes are 2 at rank 3, 3 at rank 5, and 4 at rank 6. The small-rank geometry is a discrete simplex constraint; the large-rank optimum is a polytope reconstructed from the prime-weighted normal vectors.

# Exact largest order-six coatom fiber at every rank

For rational operators of order dividing six, retain only rank N and trace at 1 (erase divisor traces at 2 and 3). Write N=12q+r with 0≤r<12. Then the largest surviving trace fiber has exactly
```
6q² + (r+3)q + [1,1,1,2,2,3,4,4,5,6,7,8][r]
```
members. This refines the [high-rank convex-body law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df9992300e31e8e43dd1522abb739768b0ab9c54/sources/artin-rational-coatom-largest-fiber-convex-body-asymptotic.md) at m=6. The first terms at ranks 1 through 6 are 1,1,2,2,3,4.

There are two rank-one blocks V_1,V_2 with traces +1 and −1, and two rank-two blocks V_6,V_3 with traces +1 and −1. Fix the number l of rank-two blocks; then the number of rank-one blocks is h=N−2l. The possible traces are sums of elements of the two arithmetic intervals [−l,l] and [−h,h], both with step two. Each interval value comes from exactly one multiplicity assignment within that block size. Their convolution is symmetric and unimodal on its parity class N−l mod 2. At the nearest-to-zero trace of that parity, the value is min(l,h)+1. Thus the maximum fiber is the larger of the two parity sums
```
A_i(N) = sum_(0≤l≤floor(N/2), l≡i mod 2) (1+min(l,N−2l)).
```
Indeed the summands in one parity class are simultaneously maximal at trace 0 or a trace of absolute value 1.

For the recurrence write N=2t+ε. At N+12 shift every old l by four, preserving parity and increasing every summand by four. The new bottom four terms at l=0,1,2,3 give totals 4 and 6 in even and odd parity. The new top two at l=t+5,t+6 give 3+ε and 1+ε, respectively, in whichever parities those indices have. Adding these to the parity counts among 0,…,t gives N+9 in *both* parities. Consequently F(N+12)=F(N)+N+9; the direct base parity sums for 0≤N<12 give the table. The error term from its leading N²/24 is explicitly N/4+O(1), not just an upper estimate.

Source reconstruction counterparts: [volume law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df9992300e31e8e43dd1522abb739768b0ab9c54/sources/artin-rational-coatom-largest-fiber-convex-body-asymptotic.md) and [exact order-six count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4ff7988382d3c0784e1f13ccc7aa8ae87b73caa6/sources/artin-rational-order-six-exact-largest-coatom-fiber.md).
