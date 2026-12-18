# The sharp multiprime shell criterion is simultaneous approximation

The [two-prime threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) generalizes to any fixed support without choosing a single pair of primes. The controlling exponent is **simultaneous** approximation of all log ratios to a common denominator. The proof uses a thin lattice box and its dual, not a product of pairwise rotation discrepancy estimates.

Fix k=d+1 log weights a_1,...,a_k>0 from distinct primes, and theta=(a_1/a_k,...,a_d/a_k). For r≥1 write E(r)=max_i ||r theta_i||. The shell consists of positive integral exponent vectors with T−ell<sum_i a_i e_i+c≤T, where c is the fixed signed offset and 0<ell≤1. For any beta>0 the following are equivalent:

1. E(r) ≥ C r^(−beta) for all r≥1, with some C>0.
2. For **every** shell sequence with T→infinity and ell T^(1/beta)→infinity, the count is asymptotic to ell T^d/(d! product_i a_i), uniformly in the log endpoint. On this scale the scaled depth and the named simplex shares are independent and uniform in their respective domains.

In particular the mean-spacing criterion uses beta=1/d, the simultaneous badly approximable condition. For a power width ell=T^(−alpha), the sharp exponent away from the boundary is alpha=1/omega, where omega=limsup log(1/E(r))/log r. No value of omega is assumed for any specific prime support.

## Uniform count from the dual minimum

Use the full lattice of (h, theta·h+j), h in Z^d and j in Z. Divide horizontal coordinates by T and the last coordinate by ell; fixed coefficients such as a_k can be kept in the bounding constants. This lattice has determinant 1/(T^d ell). The dual consists of
```
(T(v−r theta), ell r),   v in Z^d, r in Z.
```
Write Ldual for its shortest nonzero Euclidean length. [Banaszczyk's Euclidean covering-radius transference bound](https://portal.mardi4nfdi.de/wiki/New_bounds_in_some_transference_theorems_in_the_geometry_of_numbers) gives a primal covering radius O_k(1/Ldual). For r≠0 the dual length is at least max(T E(|r|),ell |r|). Under condition 1, minimizing max(C T r^(−beta),ell r) over positive real r gives a constant times (ell T^(1/beta))^(beta/(beta+1)). For r=0 the nonzero length is at least T. Thus the covering radius tends to zero, with quantitative upper bound O((ell T^(1/beta))^(−beta/(beta+1)).

After translating the last coordinate, the shell with e_i≥1 is a fixed-size simplex prism with a slightly tilted upper horizontal boundary (the inequality j≥1). Its facets and their neighborhood volumes are uniformly bounded. It has volume asymptotic to 1/(d! product_i a_i) in the divided coordinates. A nearest-lattice-point cell has diameter at most twice the covering radius and volume equal to the lattice determinant. The union of cells centered at shell lattice points therefore differs from the shell only in a boundary neighborhood of that radius, whose volume is O_k(radius). This proves the expected relative count, with error O((ell T^(1/beta))^(−beta/(beta+1)) + 1/T). The bounded polytope statement is also valid for a fixed positive-fraction log subshell and for fixed floors on the exponent shares. Comparing their volumes proves the joint product law. All constants may depend on the fixed support and beta.

Exactly the same argument allows growing named residue modulus m: fix the exponent classes and write e_i=r_i+m f_i, with positive representative 1≤r_i≤m. The new radius is T/m+O(1), the width is ell/m, and theta is unchanged. Therefore every residue class has the expected main term 1/m^k of the full count, uniformly for m^(1+1/beta)=o(ell T^(1/beta)), and the same product law holds jointly with those classes in relative error on fixed positive-volume tests.

## Empty shells from a shared rational grid

If condition 1 fails there is a sequence r→infinity with r^beta E(r)→0. Take T comparable to a sufficiently small support-dependent constant times 1/E(r), and ell=a_k/(4r). For all exponent vectors that could have log height in a fixed one-period neighborhood of T, every horizontal coefficient h_i is O(T). Thus r theta·h is within O(T E(r)) of an integer, which can be kept below 1/8 by choosing the small constant. The fractional parts of theta·h over all these vectors lie within 1/(8r) of the r-point grid. Translating the shell endpoint through one period a_k finds an interval of length ell lying between grid neighborhoods, containing no allowed height at all. Yet ell T^(1/beta)→infinity. This proves necessity, and it uses a **common denominator for every log ratio**, not separate exceptional denominators.

For the power statement, every beta>omega satisfies condition 1, giving uniformity if alpha<1/omega. If alpha>1/omega, choose beta with 1/alpha<beta<omega. Along simultaneous approximations with E(r)<r^(−beta), the empty shells just constructed have width of order 1/r, larger than T^(−alpha); one may shorten them to the required power width and still have no phases. For k=2, simultaneous approximation is just the named irrational rotation and this agrees with the continued-fraction threshold. For k>2 it identifies the arithmetic question left by the pairwise transfer estimate, without resolving it for the actual logarithms.

These are counts of fixed-support wheel phases, not of actual consecutive-prime runs.

## Unequal or partial exponent moduli via one dual test

For marks e_i modulo m_i with possibly different moduli (m_i=1 means unmarked), the same proof works directly on the translated congruence lattice. Let its normalized dual minimum in max norm be
```
H = min_(v∈Z^d,r∈Z, (v,r)≠0)
    max( max_i T |v_i/m_i−r theta_i/m_k|,   ell |r|/m_k).
```
If H→infinity, every residue class has the expected shell count ell T^d/(d! product_i(a_i m_i)), with relative error O(1/H+1/T), uniformly over the residues. The upper simplex boundary still uses the original exponents divided by T, so congruence translations only move the lattice, never the physical test region. This is a direct condition on the simultaneous dual resonance, not a requirement to bound each induced pair rotation separately.

For an explicit sufficient condition under E(r)≥C r^(−beta), let L=lcm(m_1,...,m_d) and g=gcd(L,m_k). Multiplying each first-coordinate difference by m_k L/g makes its v_i term integral and puts the same denominator |r|L/g on theta_i. Therefore for r≠0 the first maximum in H is at least a constant times
```
[T g^(1+beta)/(m_k L^(1+beta))] |r|^(−beta).
```
Together with the last coordinate, this tends uniformly to infinity when
```
(ell/m_k) [T g^(1+beta)/(m_k L^(1+beta))]^(1/beta) → infinity,
max_i m_i=o(T).
```
Writing M=lcm(m_1,...,m_k)=m_k L/g, the sufficient condition simplifies exactly to ell T^(1/beta)/M^(1+1/beta)→infinity. This returns the common-modulus bound when all marks agree, rather than losing an extra factor by separately approximating rescaled slopes.

Finally, if m_k=1 and some other exponents are also unmarked, the first maximum is bounded below by T times their simultaneous approximation error alone. Thus the sharp sufficient shrinking scale for any unmarked sub-support of at least two primes suffices, while every other mark may have modulus o(T). There is no requirement that the full supported set first be compressed to a specific pair. This generalizes the useful [two-free-coordinate register](https://github.com/eliottcassidy2000/math/blob/42a3d8a58b8fa43750cea98cef1b2ace17a7a024/research/gilbreath-shrinking-shell-growing-exponent-registers.md).

## Converse for the full marked joint law with arbitrary anisotropy

In fact H→infinity is **necessary and sufficient for the full joint simplex/depth law** along any given sequence of congruence classes, sizes, and shell placements (as usual T→infinity, ell≤1). Sufficiency is the covering-radius argument. For necessity, suppose H stays bounded along a subsequence, and choose corresponding nonzero bounded dual vectors w. In the divided, translated shell coordinates, *every* lattice point in the prescribed affine class then lies on
```
w · x in Z + phase
```
for one phase depending on the class and placement. A weak limit of the counting law cannot be uniform volume on the limiting simplex prism. If a subsequence of w tends to a nonzero vector, pass to convergence of the phases modulo one; the supports are trapped in a fixed finite union of parallel hyperplanes in the limit, a volume-null set. If w tends to zero, a bounded prism has projection diameter less than one in w's direction of evaluation, so it meets at most one of the parallel planes. Pass to a limit of the normalized direction and of the bounded plane offset in that normalized coordinate; the limiting support is trapped in one hyperplane. Empty shells already fail the claimed joint law, so they need no additional argument.

In particular the exact anisotropic obstruction is a bounded dual read that correlates log depth with a named combination of the exponent shares. It can defeat the joint law without contradicting a correct total count, or even correct coordinate marginals. This gives a converse to the anisotropic **joint-law** test, not to the weaker test of the expected count alone.
