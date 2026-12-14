# Sharp arity and cardinality for erased binary radical ranks

Let E=F_2^r act on finite sets X and Y of equal size, let J be the augmentation ideal in F_2[E], and write R_j for the dimension of J^j F_2[X] (or Y). A tuple test counts the points fixed jointly by its named elements. This note relates **erasing radical depths** to **how many simultaneous return tests can all be blind**. These are finite E-sets, not necessarily transitive or Grassmann charts.

**Theorem.** Suppose only L radical depths, all greater than 1, may differ. If every tuple of at most L+1 elements gives equal joint fixed counts, then the orbit-size histograms agree and all depths agree. Conversely, for any set of L omitted depths in {2,...,r}, there are finite sets that agree on every tuple of at most L elements and on all the retained depths, but differ at every omitted depth and in their global fixed counts. For a consecutive omitted band j,...,j+L−1, j≥2, the minimum common number of points for such a pair is
$$
 2\,3^{j-1}\prod_{s=2}^L(2^s+1).
$$
In particular one missing depth j can hide a global fixed-count difference on exactly **2·3^(j−1)** points per side, even with identical single-return cycle types; agreement on *all pairs* rules this out.

## The change of coordinates

Write n_h for the number of orbits of size 2^h and O(t)=Σ_h (n_h(X)−n_h(Y))t^h. An orbit of size 2^h has radical layer polynomial (1+z)^h. Hence
$$
 O(1+z)=(z-1)\sum_{u\ge1} \bigl(R_u(X)-R_u(Y)\bigr)z^{u-1},
$$
using equality in total dimension (depth zero). This is the inverse of the [Grassmann radical-layer substitution](https://github.com/eliottcassidy2000/math/blob/12f463f27738c9c2ba7ae2e21d51b00f0f8b270a/research/grassmann_binary_circuit_radical_depth_alternation_20261214.md). In particular global fixed-count difference is O(0), or the alternating signed sum of the omitted ranks multiplied by two.

For a uniformly random s-tuple of elements of E, the average signed joint fixed count is O(2^(1−s)): on an orbit of size 2^h, each element independently lands in the stabilizer with probability 2^(−h). Thus agreement on all tuples through size s forces these moment values to be zero for s=0,1,... . In particular agreement on singles forces R_1 to agree, regardless of whether that rank was supplied.

Set x=t−1. The polynomial O(t)/(t−2) has at most L nonzero monomials in x. If the tests agree through L+1, it vanishes at the L distinct negative points x=2^(1−s)−1 for s=2,...,L+1. A nonzero L-term real polynomial has at most L−1 negative roots, counting distinct roots: replace x by −x and use Descartes' rule, or divide by the lowest monomial and induct with Rolle. This proves the upper bound.

For sharpness with any omission set, solve the L−1 homogeneous rational equations at the points s=2,...,L for the L coefficients supported exactly on the permitted exponents u−1. The same root bound ensures the nullspace is one-dimensional (two independent solutions could cancel one term), every permitted coefficient is nonzero, and x=−1 is not a root. Clear denominators. To turn the resulting polynomial O into actual E-sets, multiply once more so each coefficient at t^h is divisible by the number of codimension-h subspaces of E. Distribute that signed orbit multiplicity equally over all their stabilizers, splitting positive and negative multiplicities into two sets. The pair then has a common fixed-count difference depending only on the rank of the subgroup tested. Vanishing tuple averages for s≤L force those rank-by-rank counts to vanish: induct on s, since tuples spanning dimension s contribute a nonzero coefficient and smaller ranks are already zero. At s=L+1 the average is nonzero by the root bound, so some tuple of that size separates the pair.

## Exact smallest consecutive-band witnesses

For consecutive depths j,...,j+L−1 the primitive orbit difference is, up to sign,
$$
 W(t)=(t-2)(t-1)^{j-1}\prod_{s=2}^L(2^{s-1}t-1).
$$
It is primitive by Gauss's lemma and the individual factors. Every nonzero integer orbit difference satisfying the hypotheses is an integer multiple of W, because the nullspace above is one-dimensional. Its coefficients alternate in sign (all roots are positive). Therefore half the absolute dimension sum is |W(−2)|/2, the claimed minimum common size. Common extra orbits can only enlarge it.

To attain the bound **without symmetric scaling**, first work on E_0=F_2^(L+1). For each subgroup H of codimension h put the signed multiplicity
$$
 2(-1)^h 2^{h(h-1)/2}/2^h
$$
on E_0/H. This is integer for all h. Its fixed-count mark on K≤E_0 is 2 times Σ_(H≥K) μ(H,E_0), hence zero for K proper and two for K=E_0. The identity follows from the Gaussian binomial recurrence, which gives Σ_h [n choose h]_2 (−1)^h 2^{h(h−1)/2}=∏_(i=0)^(n−1)(1−2^i). The signed orbit polynomial of this virtual action is (2−t) times the product of (1−2^i t) for i=0,...,L−1, again by the same recurrence. Now take an external Cartesian product with j−2 copies of the signed C₂-set “one free orbit minus one fixed point.” Each factor multiplies the orbit polynomial by t−1. The resulting virtual action has exactly W up to sign; stabilizers in distinct factors are products, so positive and negative pieces never cancel except as recorded. Every at-most-L tuple still has zero fixed-count difference, because its projection to E_0 stays proper. Use the quotient E↠F_2^(j+L−1) if the ambient rank is larger. This proves attainability at the polynomial lower bound.

At j=2,L=1 this gives two six-point sets: a free four-point orbit and two fixed points on one side, the three index-two orbits on the other. They agree on each single return, but not on a pair spanning E. At j=2,L=2 it gives 30 points per side, with agreement on all pair tests while precisely depths two and three differ. At j=4,L=1 the sharp size is 54 per side. Neither upper-bound point count is a transitive-carrier claim or a construction over the rational primes.

## Mechanism

The [coefficient-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/grassmann-rank-metric-coefficient-register.md) isolates the stabilizer information a joint read needs. Here radical rank erasures create a sparse polynomial, and synchronizing more returns imposes specific evaluation zeros on it. The subgroup-lattice Möbius action realizes the required zeros pointwise, not just after averaging. For the finite fixed-count read that distinction is precisely what makes the extremal witness attain the numerical lower bound.

## Optimal repair using depth–precision windows

For the binary integral ideal, the [depth–precision identity](https://github.com/eliottcassidy2000/math/blob/b7b379bfb02933db26865f613d1359b5355d05de/research/grassmann_integral_radical_bifiltration_and_precision_windows_20261214.md) gives log image size I(b,h)=Σ_(i=0)^(h−1) R_max(1,b−i) modulo 2^h. With the retained ranks known, each new read is a sum over one consecutive interval of the **ordered omitted depths** (possibly empty); any such interval is available. This uses only these window observables, not the generic linear rank from the separate coefficient-register theorem.

For a nonempty set of omitted depths greater than one, let A count parity changes between consecutive elements of that ordered set. The exact number of window queries needed to recover the global fixed count is **ceil((A+2)/2)**, even with adaptive queries in the worst case. In particular a consecutive band of L omissions costs floor(L/2)+1, and holes all of the same parity cost only one window.

Indeed evaluating the change-of-coordinates polynomial at zero says the missing contribution to the fixed count is the alternating-by-depth weighted sum, with weights ±2. Ignore the factor two. One whole-interval query supplies the initial sign at every omitted index. For every opposite-sign run, one correction interval flips all its weights. This takes 1+ceil(A/2) queries. For the lower bound, take the forward discrete difference of a candidate weight vector, with zero outside the ordered omitted indices. The target has A+2 nonzero boundary entries; an interval can supply only two boundary entries. Hence no smaller family of interval rows spans the target. Every such insufficient bank has an integer vector in its kernel on which the target is nonzero. Its signed orbit polynomial is integral by the change-of-coordinates identity. One can choose a single baseline orbit histogram with enough copies of each orbit size to permit the corresponding signed perturbation for every insufficient bank: after subtracting known ranks there are only finitely many distinct interval rows. Run an adaptive algorithm on that baseline and use the perturbation for the realized bank. It keeps every given rank and every queried value, yet changes the fixed count. Thus the adaptivity does not improve the worst-case bound.
