# Erdős #25: one-sided unit-spectrum approximations

**Status:** PROVED extension of the
[sparse unit-spectrum comparison](erdos25_sparse_unit_spectrum_erdos_20261210.md).
Unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
remains OPEN.

## Uniform upper majorants suffice

Use the notation of the sparse-spectrum theorem: first enlarge high
valuation equalities to lower bounds and write F_v(u) for the
relaxed hit indicator at valuation vector v, viewed as a function
of formal unit phases u. Suppose that for each v there is a real
nonnegative trigonometric polynomial P_v satisfying

`
   F_v(u) ≤ P_v(u) for every u,
   ∫(P_v−F_v) du ≤ ε_X.
`

All P_v have Fourier support in the same set Γ_X of size s_X,
whose individual conductors are ≤(log X)^B for fixed B. If
ε_X→0 and log(s_X+log log X)=o(sqrt(log log X)), the same deterministic
logarithmic density conclusion holds. No sparsity is required
of the exact union F_v itself, and P_v need not be monotone in v.

**Proof.** Use the same capped harmonic product and good
fair-prime reservoirs. For fixed bits outside a selected
reservoir, first force the hit indicator to the all-one reservoir
valuation v⁺ (which is legal because F_v is increasing in those
coordinates). Force the cutoff to all-zero, obtaining its constant
factor B⁺. Only then replace F_{v⁺} by P_{v⁺}; no monotonicity of the
polynomial family is used. Every Fourier coefficient of P_{v⁺}
has modulus at most its mean, at most 1+ε_X by nonnegativity.
Thus mixing on Γ_X bounds the marked expectation for this envelope
by B⁺∫P_{v⁺}+O(s_X(1+ε_X)exp(−ck)). Choose k a sufficiently
large constant times log(s_X+log log X). The mean differs
from B⁺∫F_{v⁺} by at most ε_X. Bad reservoirs use the Boolean
indicator directly, so large pointwise values of P_v are harmless
there. The forcing comparison for F and the cutoff, and then
Harris/Kubilius and first-witness restoration, proceed unchanged.
The lower limit comes from finite prefixes. ∎

## Low-order overlap as a sufficient certificate

At each relaxed valuation chart let T_v count the unit predicates
that hold among its eligible rules. Each individual predicate may be
an arbitrary cylinder. Suppose each one draws its spectrum from a
common pool of s₀ characters of conductor at most M. For an odd
integer k, take the Bonferroni polynomial
`P_v=Σ_{j=1}^k (−1)^{j+1} binom(T_v,j)`.
It majorizes 1_{T_v>0}, is nonnegative, and has spectrum among
products of at most k of the pooled characters. Its mean excess is
at most `E_u binom(T_v,k+1)` by the next Bonferroni truncation.
Consequently it suffices, along active cutoffs, to have an odd
k=k_X with
`
   k log(2+s₀)+log log log X = o(sqrt(log log X)),
   M^k ≤ (log X)^B,
   sup_v E_u binom(T_v,k+1) = o(1).
`
The product conductor is at most the product of the individual
conductors, and padding with the principal character bounds the
number of products by (1+s₀)^k.

For example the moment criterion holds for k→∞ if the eligible
unit predicates on each relaxed chart are independent under Haar
and their probabilities sum to a common bounded constant C.
The bound is then C^{k+1}/(k+1)!. The same criterion allows dependent
predicates whenever their actual high factorial moments are small.
Repeated equivalent predicates can be deduplicated first.

**Boundary.** An L¹ approximation without an upper envelope is not
enough for this proof: an arithmetic phase can visit an exceptional
set that has very small unit Haar measure. Also the overlap test
must be checked after relaxing the high valuation tests, which can
activate more predicates on a chart than the original exact rules.
