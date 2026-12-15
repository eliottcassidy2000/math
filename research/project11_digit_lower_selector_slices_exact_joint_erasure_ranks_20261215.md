# Joint erasure ranks on the selector's digit-lower integer slices

**Scope:** an exact extension of the [free-slot interval trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/526c7deffdfed8f140878c4bbbc0d4eba815db5b/notes/project11-selector-free-slot-interval-and-fixed-factor-order-code.md) and [consecutive-address Witt rank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/70c0338bcf49f24c0dbe5390212bd1ff120367b0/notes/project11-consecutive-address-slice-exact-witt-evaluation-rank.md). In the original selector an unused integer slot with fixed auxiliary denominator has a literal height interval. If several unused slots are independent, their product is legal. One may also deliberately pick a smaller staircase of these allowed inputs for an external audit. No arbitrary restriction of the internal comparison layout or pooling of rule outputs is inferred from Lean.

## The exact formula, including every joint support size

Let D be a coordinatewise **digit lower set** in {0,…,p−1}^m: if a digit vector belongs, every smaller vector coordinate by coordinate belongs. Let F⊆D be a second digit lower set of allowed monomial indices. A total Witt weight cap H, possibly with additional nonnegative coordinate weight caps, is an example of F after restriction to D. Integer boxes 0≤x_i<L_i and integer simplexes ∑x_i≤T are digit lower sets after expanding each integer in base p. A translated box must move its marked centers back along the same integer translation, not simply keep its old digits as labels.

Evaluate the F_p-span of monomials indexed by F at every digit point in D. It has dimension |F|. For a∈F let U_D(a)={b∈D:b≥a coordinatewise}. For any 1≤r≤|F|, the exact minimum number of named addresses in the union of the supports of r independent readouts is
```
d_r = min_{J⊆F, |J|=r} | union_{a in J} U_D(a) | .
```
In particular d_1 gives the full external bank's error/erasure limit 2e+u<d_1, while d_r is the first possible size of a set of erased addresses hiding an r-dimensional ambiguity. This is an incidence count, not simply total rank or a norm bound.

**Proof.** The polynomials N_a(X)=∏_i binom(X_i,a_i) have their single top monomial a with unit coefficient and all other exponents below it coordinatewise. They are a basis over any lower F and evaluate on D in a triangular matrix with diagonal 1 on F. The support of N_a on D is exactly U_D(a). The easy half of the formula follows by taking these basis elements for a∈J.

For the other half choose a monomial order and echelonize a given r-dimensional subspace to distinct leading exponents J⊆F. For each b in the indicated union choose one a∈J with a≤b; multiply its polynomial by X^(b−a). The resulting function is still supported in the same union of supports of the subspace. Reduce it to monomials indexed by D: for each exponent γ outside D the monic falling-factorial product ∏_i∏_(j=0)^(γ_i−1)(X_i−j) vanishes on D and has leading monomial X^γ, so substitution eliminates that monomial without raising order. The target b is inside D and remains the leading exponent. These functions for distinct b are linearly independent since monomials in D evaluate injectively by the same triangularity. A space of functions supported on a set of addresses cannot have dimension larger than that set. This proves the lower bound, and also shows that high monomials outside D do not add to the evaluation rank if allowed before restriction to D.

The ordinary Cartesian case has U_D(a) of size ∏(s_i−a_i); compare [López, Rentería-Márquez, and Villarreal](https://arxiv.org/abs/1202.0085). The digit-lower formulation here retains the *joint* staircase and all erased subspace ranks.

## A small control where rank does not price robustness

Take p=2, x,y in {0,1,2,3}, with x+y≤3, and integer digit weight cap 2. There are ten addresses and six basis readouts. The exact whole hierarchy is **1,4,6,8,9,10**. Despite rank six, a single strategically erased address can hide a nonzero readout; hiding two independent readouts requires four erasures. Checked the formula against the kernel rank after every possible erasure pattern in 230 small binary and ternary box/staircase and cutoff cases. For the example the per-digit coordinate weights are (1,2,1,2); no carry-free approximation is made when mapping an integer to its marked digits.

## Chart move versus test move

The [moving-center Smith theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e2122a49611f3529cfea57dca9870229a231927e/notes/heraclitus-mixed-precision-witt-shear-grid-filtered-rank-20261215.md) studies when an affine chart carries its filtered tests and centers together. Here any bijection carrying the entire evaluation code also carries every d_r. But equal dimension alone, or a shear that moves centers without carrying the named test space, does not establish that. A marked staircase or linear pool used internally in M56765 still needs an admissibility proof on the selected layout.
