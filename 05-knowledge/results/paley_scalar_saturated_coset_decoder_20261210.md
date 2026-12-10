# Exact coupled law on a fully occupied dyadic coset

**PROVED.** This identifies the remaining observations when a complete
weight coset is occupied, including collisions that change the pooled
antipodal totals. The
[fixed-total transfer test](paley_scalar_coupled_row_antipodal_boundary_20261210.md)
does not require saturation but does require those totals to be fixed.
The [six-weight boundary](https://github.com/eliottcassidy2000/math/commit/7a7ad7a6c6ccbabb67f33a06e14270e6bcbab7c7)
is about the first possible collision, not about these marks for larger supports.

Work modulo Q=2^J, J>=2, with independent copies S_i of the scalar
X²+YZ, whose inputs are independent Haar in Z₂. Assume the weight
support is exactly
```text
u + h {0,1,...,2^t-1},    h=2^(J-t),    1<=t<=J.
```
Let m_j>0 be the count at slot j. Define T=sum m_j, E=sum over even j
of m_j, and B=sum j m_j. Fix the coset and its coordinate u.
Then two multiplicity profiles have equal coupled laws
(sum w_i S_i, sum S_i) exactly as follows:

- Always retain T and E mod 4.
- If J>=3 and t>=2, also retain B mod 4.
- There are no further observations.

The one-slot case (t=0) has only T. The coset itself is not assumed hidden:
the zero set of the primitive coupled row recovers the support.

## Proof

Replace W by W-uU; this is an invertible change of the observed pair.
The joint Fourier coefficient at (a,b) is a product of scalar factors
φ_Q(b+ahj), indexed by the slots with multiplicities. For ah not zero
mod Q, write k=v₂(ah)<J. The values ahj cover the subgroup
2^k Z/QZ because all slots are occupied and k>=J-t. Therefore
if b is divisible by 2^k, some argument equals Q/2 and the
coefficient vanishes. This decision does not depend on multiplicities.
If ah is zero, every factor is φ_Q(b) and only T matters. The
case a=0, b=Q/4 reads T by its nonzero magnitude.

In the remaining case write b=2^s r with r odd and s<k, so all
arguments have valuation s. Put d=J-s>=2, l=k-s>=1, and
ah=2^k v for an odd v. The common magnitude per copy is
2^((1-3d)/2). The normalized phase at effective conductor 2^d and
odd numerator z is ζ_8^z for odd d and ζ_8^(chi_4(z)) for even
d, where chi_4(z)=1 if z=1 mod 4 and -1 otherwise. See the
[scalar phase formula](paley_legendre_arbitrary_weight_dyadic_register_criterion_20261210.md).
Thus in this row:

- For odd d the total phase exponent is rT+2^l vB mod 8.
  At l=1 it depends on B mod 4; at l=2 only on B mod 2,
  already fixed by T-E mod 2; at larger l only on T.
- For even d and l=1 the total phase exponent is
  chi_4(r)(2E-T) mod 8, since adding 2v flips the sign.
  For l>=2 it is chi_4(r)T.

These formulae prove sufficiency. Necessity of E mod 4 comes
from d=2,l=1, reachable by choosing ah=Q/2 and b=Q/4.
Necessity of B mod 4, when present, comes from d=3,l=1:
choose ah=Q/4 and b=Q/8 (possible exactly when J>=3 and t>=2).
For t=1 all nonzero ah have k=J-1, so a row of odd d>=3
has l=d-1>=2 and cannot see B mod 4. For J=2 no such d is available.
This proves the equivalence by finite Fourier inversion.

## Pooled-total obstruction

For J>=2, use a full four-slot coset (t=2). The two profiles
`(5,1,1,1)` and `(1,5,1,1)` have equal T, E mod 4, and B mod 4,
yet have opposite pooled counts 6 and 2 on their two antipodal
pairs. Thus even the **entire** coupled law need not recover
pooled totals. At Q=8, with slots 0,2,4,6, this equality can be
checked without Fourier arithmetic by convolving integer histograms
for the eight factors (wS,S), where the histogram for S enumerates
all Q³ triples. The same convolution separates the profiles with
one, two or three of those four extra copies transferred, as predicted
by E mod 4. The general nonsaturated rank problem remains open.
