# A polynomial bound for the residual Witt Euler product, and a sharp single-pair loss

Follow-up to [Euler's projective Euler product](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9eda9f20a45a95d50d244b5e30fb4d9151822836/sources/frobenius-witt-projective-normalized-euler-product.md). Here the finite bad-place invariant is bounded by explicit *homogeneous* heights, with denominators attached to the same rational points. The bound is not claimed optimal; a single collision already rules out a configuration-independent positive local lower bound.

Take d even, g=3d/2 distinct rational projective points, and three marks with one wedge plane per point. Represent point i by a primitive integral pair (a_i,b_i), allowing infinity. Let
```
B_ij = a_i b_j − a_j b_i,   V = abs(prod_(i<j) B_ij),  beta=2(d−1)/(g−1).
C_p = max over i of the sum of the d−1 largest v_p(B_ij), j != i.
B = prod_p p^C_p.
```
Write U_p=(kappa_p^hom/K(p)) p^(−beta v_p(V)), where K(p) is the separated slope and kappa_p^hom integrates the critical product of inverse-square norms of the three homogeneous degree-(d−1) evaluations at the primitive pairs. This is the same local normalized factor as in Euler's formula: an affine chart multiplies the slope by prod |b_i|^(−2(d−1)) when passing to homogeneous evaluations, while the homogeneous Vandermonde adds prod |b_i|^(g−1). Chart infinity can be handled directly using binary forms. Then the finite intrinsic factor U satisfies
```
const_(d,epsilon) V^(−beta−epsilon) <= U <= const_d B^(3d) V^(−beta).
```
Here B<=V. In a chosen integral projective frame of height H=max_i(|a_i|,|b_i|), V<=(2H²)^binom(g,2). Since the local normalized factors are projectively invariant, the upper bound can be minimized over rational frames. There is no coordinate-denominator loss.

## Upper bound by interpolation and conditioning on exactly the deep nodes

Fix p. For any d nodes, the binary Lagrange interpolating form at node i is the product of the other d−1 linear forms vanishing at those nodes, divided by the corresponding d−1 brackets. It has coefficients of valuation >=−C_p. Thus on the primitive coefficient shell at most d−1 named evaluations can have vector valuation >C_p. Split by the exact set I of such evaluations, with |I|=s. All others cost at most p^(2C_p(g−s)).

For the s deep nodes, the partial evaluation map has an s-row minor of valuation <=V_I=sum_(i<j in I) v_p(B_ij). To see this, first take s degree-(s−1) monomials: the square determinant is the homogeneous Vandermonde. If degree d−1>s−1, instead select a basis of degree-(d−1) test forms over the fraction field as follows. For p with a residue projective point off I, multiply each monomial by the same linear form to power d−s, using a linear form unit on I. For arbitrary p, an integral change is not needed: pass to a finite unramified extension with enough residue points to choose such a linear form. The determinant of the resulting test forms is the Vandermonde times a unit at each row. Expansion of this determinant into minors over the extension shows that at least one original degree-(d−1) monomial minor has valuation <=V_I. This also works when some nodes are at infinity. For I empty there is no condition.

The evaluation distribution over the p-adic coefficient lattice therefore has density at most p^(3V_I) relative to product Haar on the s evaluation vectors. Removing the primitive-shell condition only increases our upper bound. For an unrestricted Haar vector Z of size three,
```
E[p^(2v(Z)) 1_{v(Z)>C_p}] = G_p p^(−C_p−1),  G_p=1+p^−1+p^−2.
```
The local shell integral is thus bounded by the sum over |I|<=d−1 of
```
p^(2C_p(g−s)+3V_I) (G_p p^(−C_p−1))^s.
```
For each i in I its internal total valuation is <=C_p, so 2V_I<=sC_p. Factoring out p^(3d C_p) leaves at most (1+G_p p^(−1−3C_p/2))^g. On the bad primes C_p>=1; this product is bounded by an absolute convergent product depending only on d. Also K(p)>=1−p^(−3d) directly from the primitive probability, so division by K at the bad primes still costs only a bounded product. At good primes U_p=1. The upper bound follows. For the lower bound kappa_p^hom>=1−p^(−3d) (primitive measure, all weights >=1) and K(p)<=G_p^g; the loss at the bad primes is at most const_(d,epsilon) times V^epsilon, since G_p^g<=p^epsilon beyond a fixed finite prime threshold.

## One colliding pair: exponent 1−beta instead of 0

Fix p>=g−1 and d>=4, and take 0,p^c (c>=1), plus g−2 nodes in distinct nonzero residue classes. Then kappa_p^hom is comparable to p^c with constants independent of c, and the normalized factor U_p is comparable to p^((1−beta)c). This tends to zero since beta>1. The exponent p^c comes from one pair, not the uniform-cluster dilation.

For the lower bound, set X=F(0), Y=(F(p^c)−F(0))/p^c, and require the evaluation Z at one isolated node to be primitive. The map to (X,Y,Z) is surjective integrally by the first three monomials (its determinant is a unit). The primitive Z guarantees the coefficient vector is primitive. Other omitted node weights are >=1. For independent uniform X,Y, the pair integral is exactly
```
J_c = (1−p^−3) sum_(h=0)^(c−1) p^h + p^c G_p².
```
Indeed depth h=v(X)<c produces equal valuations h; for v(X)>=c divide X by p^c, so the two normalized evaluations are independent uniform. This gives the lower bound (1−p^−3)J_c.

For the upper bound, partition primitive coefficient polynomials by their residue vector polynomial. At most d−1 distinct residue-class roots occur. If the class of the pair is a root there are at most d−2 active isolated nodes. Their evaluations together with X and Y are a surjective linear map over O, by the confluent Vandermonde criterion: modulo p, they are evaluation and first derivative at 0 and simple evaluations at distinct nonzero classes, and interpolation is possible in degree below d by the polynomial CRT. Remove the cell condition when integrating the nonnegative weights of these active nodes; inactive weights were one on the cell. The result is at most J_c G_p^(d−2) per such cell. With the pair inactive the integral per cell is at most G_p^(d−1). There are finitely many cells independent of c. This proves the sharp exponent, since only the bracket of the pair is nonunit.

## Three archive transfers

* [Sylvester's telescoping remainder](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e): preserve the leftover after peeling digits. The primitive shell separates off the deep nodes, and their geometric tails supply the exact cost of restoring the margin.
* [Golden-shadow coordinate change](https://github.com/eliottcassidy2000/math/commit/9d5509b08f9b32cc98d4523e57c0c57f07983389): track the chosen coordinate and its normalization. Here primitive homogeneous pairs let infinity and affine denominators use the same bracket price.
* [Signed Lonely Runner valuation ledger](https://github.com/eliottcassidy2000/math/commit/68d195214c3edd7c20af842f579d3743a5a5a9a7): classify exact collision strata before summing them. Here which nodes collide determines the evaluation rank and the deep tail, not just how many congruences are tested.

These are explicit polynomial bounds for this residual toy invariant, not a height theorem for the proposed absolute shtuka or a Diophantine application.
