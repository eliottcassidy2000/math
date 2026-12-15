# A named Artin–Schreier multiplier costs r phase reads, not p^r

Use [Shannon's coherent normal atlas](https://github.com/eliottcassidy2000/math/blob/d924fdd2b61cb652c7169aa795a0df1e6711b3ad/research/project11-witt-coherent-normal-read-isometry-to-phase-functions.md) and [Cauchy's fixed-multiplier support test](https://github.com/eliottcassidy2000/math/blob/92562aa368afde38b3bf600592ae2ade653c6949/research/project11-witt-phase-atlas-exact-count-fixed-multiplier.md). This prices a particular multiplier at the residue digit, allowing a choice of marked chart (or imposing trace compatibility on the choices). It is not a bound for arbitrary Witt multipliers at higher precision.

Let k_r=F_(p^(p^r)), r≥1, with absolute p-Frobenius σ. Fix y in k₁ with y^p−y=1. For w∈k_r of trace one to F_p, the phase coordinates use σ^j w as trace rows. Write y w=f(σ)w with f∈R_r=F_p[z]/(z^(p^r)−1). Then:
- the **minimum support of f over all trace-one weights** is exactly r (including for adaptive reading of individual phases on arbitrary data);
- for a trace-compatible family w_r, the coefficient a_(0,r) of phase zero satisfies a_(0,r−1)=a_(0,r)+1 for r≥2. Simultaneous separate-stage optima are impossible. Given any c₁∈F_p, there is one coherent choice of charts attaining the sharp profile r+1[c₁−(r−1)≠0] for all r;
- in these same charts any degree-h polynomial multiplier in y costs at most binom(r+h,h) phase reads. In particular a marked quadratic needs O(r²) reads, not p^r.

## Exact constraint on phase coefficients

Every trace-one w is normal: for d=p^r and δ=σ−1, δ^(d−1)w=Tr(w)=1, so the successive differences form a basis. On normal coordinates R_r put D=z d/dz. Since σ^j(y)=y+j, multiplication by y is the operator L=f−D. In characteristic p, D^p=D; the derivative is well defined on the quotient since p divides d. The identity y^p−y=1 gives
```
f^p − f_(p-divisible exponents) = 1.      (∗)
```
Indeed (D+g)^p=D^p+D^(p−1)(g)+g^p as an identity of operators with multiplication by g. This is the rank-one [Jacobson formula](https://jep.centre-mersenne.org/item/10.5802/jep.169.pdf); for a direct check, the difference from D^p commutes with multiplications by iterating the commutator p times. Evaluate at 1: the iterated product rule sums over partitions of p labels, and under the cyclic permutation of labels all orbits cancel except the singleton partition and the one-block partition, giving g^p and D^(p−1)g. Use −D for L and D^(p−1)(z^j)=0 for p|j and z^j otherwise.

Writing f=Σ a_j z^j mod z^d−1, the zero coefficient of (∗) is

    Σ_{t=1}^{p−1} a_(t p^(r−1)) = 1.

For a nonzero exponent j divisible by p, its coefficient equation is a_j=Σ_{i:pi=j (mod d)}a_i. A nonzero coefficient at valuation r−1 therefore forces one at valuation r−2, and so on down to valuation zero. There are at least r distinct nonzero phases apart from phase zero. The polynomial F_r(z)=Σ_{j=0}^{r−1} z^(p^j) satisfies (∗) with exactly r phases, as does adding a base constant (which does not change the constraint).

## Realization by changing the trace weight

It is not enough to write down F_r; one must realize it by an actual chart. Start with any trace-one normal weight w and its polynomial f. Changing to g(σ)w changes f to f−(Dg)/g whenever g is a unit. For any target F satisfying (∗), h=f−F obeys h^p−h_(p-divisible exponents)=0. The same operator formula implies (D−h)^p=D−h. Thus it is diagonalizable with eigenvalues in F_p. Decompose the unit 1 into its eigenspaces; at least one component is a unit in the local ring R_r. Multiplication by z shifts eigenvalue by 1. Therefore some unit g lies in the zero eigenspace, and f−(Dg)/g=F. Divide g by g(1) to restore trace one; this does not alter F. Taking F=F_r proves sharpness, using the fixed-multiplier necessity cited above for any selected chart.

For trace compatibility, the lower expansion is the folding of the upper polynomial modulo z^(p^(r−1))−1. This follows by tracing y w_r and each σ^j w_r to the old field. Its constant coefficient is a_(0,r)+1 by (∗). The coherent target polynomials F_r+c₁−(r−1) fold to one another. Choose realizations inductively: the trace of an upper realization has the desired polynomial and trace one. The prescribed old weight differs from it by a unit in the old group ring satisfying Dg=0 (because their polynomials coincide) and g(1)=1. Such a unit has only exponents divisible by p; lift those coefficients to the upper ring and normalize g(1) to 1. It keeps the upper polynomial unchanged and makes the weight trace down to the specified old one. Start at r=1 and put w₀=1. This proves coherence and the asserted exact occupied-phase profile, including the compulsory drift of the constant term. Trace-one residue weights can in turn be lifted to integral trace-compatible weights, correcting their relative traces by one element of suitable trace at each stage; no higher-digit sparsity is claimed from that lift.

## A concrete named quadratic

Let f=F_r+c₀ at the current stage. Multiplying by a polynomial in y is applying the same polynomial in f−D to 1. Differentiation by D introduces no new monomials, and multiplication by f shifts by one of r named positions (or does not shift). Thus degree h involves only sums of at most h of those positions, giving the binomial bound. For example at p≥5, the residue multiplier E_c=(y+c)²−1 from the [fourth-face residual chart](https://github.com/eliottcassidy2000/math/blob/42801a59d78f2c0887bf2db32ad2012841cf5980/research/project11-degree60-fourth-face-residual-norm-one-quadratic.md) has exact polynomial
```
(F_r+c₀+c)^2 − z − 1.
```
The distinct pair exponents p^i+p^j cannot wrap or coincide with single exponents. With a=c₀+c the count is exactly
```
r(r+1)/2 + (r−1)[a≠0] + [2a≠1] + [a²≠1].
```
This prices the specified first-digit quadratic multiplier. [Hadamard's actual second residual digit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/501f2e27fc900f18feb3be54ecd210b6177cc7c7/notes/project11-actual-fourth-residual-second-digit.md) is not generally quadratic, so the formula is not a uniform higher-Witt claim.

## Archive connections

- [Pincherle operator derivative discussion](https://github.com/eliottcassidy2000/math/commit/ef4228d223195223ea96cb97bcd096113bc0ce81) suggests keeping the commutator with multiplication. Here the exact commutator yields the Euler derivative D and rules out a multiplication-by-circulant shortcut.
- [Sparse marked Hall interfaces](https://github.com/eliottcassidy2000/math/blob/9a603a207bd5bfdb8763ec5024b3b6f5ab0495c7/research/erdos600_unit_target_sparse_neighborhood_kernels_20261214.md) distinguish uncompressed inputs from the support required for a particular target. Here the compressed support has r named phase addresses.
- [Central-binomial shared defect](https://github.com/eliottcassidy2000/math/blob/9c0d911bcb0c2e16bf9a9028623a0f00957c8aec/research/fermat_gilbreath_shared_defect_budget_all_depths_20261213.md) tracks a charge along a chain. Here nonzero coefficients are forced down an exact p-power chain rather than inferred from a total count.

No claim of a common prime-independent chart or a certified Lean-selected multiplier.
