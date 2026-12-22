# Exact normed evaluation quotient for tame Fermat support charts

This refines the [squarefree support obstruction](shannon_absolute_fermat_squarefree_support_flag_20261214.md) and [full-depth character bound](shannon_absolute_fermat_all_character_nonvanishing_power_gap_20261212.md). Instead of charging the determinant of a section space containing a large vanishing kernel, use the actual successful evaluation quotient and keep every tame character. The result is explicit; it does not provide the missing effective slope estimate.

## Setup and exact lattice

Take a,b,c positive, pairwise coprime, a+b=c, ell prime at least 5, ell not dividing abc. Set x=a/c and consider the homogeneous degree d=ell m lattice, m>=1, on C: U^ell+V^ell=W^ell. Keep the integral section model at every prime, and at each p dividing abc impose Gauss valuation at least mE in the entire relevant cusp bank at radius p^(-E/ell), with E=v_p(abc). On a squarefree abc this is exactly the support-only lattice.

On the full geometric fiber, W=1 and the basis consists of U^i V^j for 0<=i,j<ell and i+j<=d, the coordinates u^ell=x, v^ell=1-x. Write the rational coefficients of an evaluated section as alpha_(i,j). The exact image lattice is the direct sum of D_(i,j) Z in these coordinates, where
```
D_(i,j) =
  product over p^E || a of p^ceil((m-i/ell)E)
* product over p^E || b of p^ceil((m-j/ell)E)
* product over p^E || c of p^ceil((i+j)E/ell).
```
To prove necessity, at p != ell average the section values over the ell^2 geometric points against the inverse character. This bounds the p-adic norm of alpha u^i v^j by the corresponding pointwise Gauss bound, with no denominator loss. At p|a the normalized frame W is a unit, |u|_p=p^(-E/ell) and |v|_p=1, hence the first ceiling. Swap u and v at p|b. At p|c the affine frame W=1 is not of unit size: both |u|_p and |v|_p equal p^(E/ell), and rescaling d=ell m exactly cancels p^(-mE). This gives the third ceiling. At unmarked p, c is a unit and reduction by U^ell=a/c, V^ell=b/c shows alpha integral, including at ell. Only terms with i+j<=d can occur, since that reduction never raises degree.

For sufficiency, lift the generator in each coordinate by the integral homogeneous monomial D_(i,j) U^i V^j W^(d-i-j). Its norm at every marked cusp satisfies the required valuation: at p|a the bank parameter is U, compensated by the first ceiling; at p|b it is V; and at p|c it is W and the third ceiling compensates exactly the remaining valuation. The lifts supply all generators simultaneously. In particular this is an integral splitting of evaluation as a Z-module, not an asserted Frobenius-compatible categorical section.

## Archimedean quotient and slopes

Give sections the sup norm of |f|/max(|U|,|V|,|W|)^d and give the image its quotient norm (infimum over all lifts). Then for any alpha,
```
max_(i,j) |alpha_(i,j)| x^(i/ell)(1-x)^(j/ell)
 <= ||alpha||_quot <= sum_(i,j)|alpha_(i,j)|.
```
The lower bound is Fourier averaging at the geometric fiber in the normalized frame; the upper bound uses the simultaneous monomial lifts. If x stays in [eta,1-eta], the bounds differ in comparison to max |alpha| by factors depending only on eta and ell, **uniformly in m and abc**. Thus the logarithms of every successive minimum differ from the sorted log D_(i,j) by at most a uniform constant. This follows by sandwiching between scaled coefficient cubes; the successive minima of a diagonal lattice in the coefficient cube are the sorted diagonal entries.

On the squarefree family (a,b,c)=(k,k+1,2k+1), and for m>=2, D_(i,j)=(ab)^m c^ceil((i+j)/ell). The three scales are exactly (ab)^m, (ab)^m c, (ab)^m c^2 with multiplicities 1, ell^2-1-g, g, where g=(ell-1)(ell-2)/2. The middle/upper count comes from counting lattice pairs i+j<=ell; the upper triangle has exactly g points. At ell=5 the multiplicities are 1,18,6. The largest-scale block has size the genus, a consequence here of the triangular character cutoff, not a cohomological comparison. The determinant of the evaluated lattice in its indicated rational coordinates is (ab)^(m ell^2)c^(ell^2-1+g), rather than the determinant of the ambient section lattice.

The previously established determinant-scale obstruction therefore persists before passage to the quotient, while the quotient itself no longer mixes visible and invisible directions. The next genuinely new input would have to change the local norms or give a nonvanishing mechanism that does not use the ambient determinant. This is a concrete comparison datum, not an absolute shtuka or a proof of abc.
