# 039: Rule90 Mersenne/Fermat-neighbor complementary spectrum and exact cycle law

Scope: [000039-pke-from-circular-shallow-cipher](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000039-pke-from-circular-shallow-cipher) is cryptographic; manifest only inspected. Independent cellular automata and finite-field graph harmonic analysis, not any cipher model.

Let q=2^s, s>=2. On binary rings of size q−1 and q+1, use Rule90 D=S+S^{-1}. At each odd size there is a one-dimensional constant kernel and a complementary stable even-sum subspace. Over F_q, the stable spectra of the two rings are:
* size q−1: λ∈F_q^*, Tr(1/λ)=0, each multiplicity 2;
* size q+1: λ∈F_q^*, Tr(1/λ)=1, each multiplicity 2.

Consequently the direct sum of their stable dynamics over F₂ is linearly conjugate to TWO copies of the ordinary cyclic shift on q−1 sites. This is an exact two-shore Frobenius gluing theorem, including characteristic polynomial, minimal polynomial, and every iterate fixed-point count, not just equal dimensions.

## Proof
Since both ring lengths are odd, the cyclic shift is diagonalizable over an algebraic closure (its characteristic roots are distinct). For shift root α, D has eigenvalue α+α^{-1}; the zero eigenvalue occurs just at α=1, whose binary eigenline is the constant vector. The even-sum complement is invariant and contains every other eigenline.

For λ nonzero, α must solve X²+λX+1=0. Substituting X=λu gives u²+u=λ^{-2}. The Artin-Schreier image in F_q is the trace-zero hyperplane, and Tr(λ^{-2})=Tr(λ^{-1}). If trace zero, the two distinct roots lie in F_q^* and each has order dividing q−1. Otherwise roots lie in F_{q²} outside F_q, exchanged by q-Frobenius; their product1 gives α^q=α^{-1}, so order divides q+1. Conversely every nontrivial root on either ring gives the indicated λ; roots α and α^{-1} are distinct since characteristic2. This proves both multiplicities.

Across the stable pair every λ∈F_q^* occurs twice. Both operators are semisimple and the two-copy shift on q−1 has exactly this same Frobenius-equivariant characteristic spectrum. Over F₂ semisimple conjugacy classes are determined by irreducible factor multiplicities of the characteristic polynomial, proving the claim.

## Consequences
For every t>=1, the number of simultaneously periodic pairs with D^t fixed is 2^{2 gcd(t,q−1)}. Exact period t counts by Möbius inversion are Σ_{d|t} μ(t/d) 4^{gcd(d,q−1)}. Every state is periodic after removing the constant null direction. The paired period is q−1. In fact each stable ring separately has operator period q−1 for q>=8: its distinct eigenvalue set has size q/2−1 or q/2, strictly greater than (q−1)/3, the largest possible proper subgroup bound in the odd cyclic group F_q^*. At q=4 the small shore has period1, the large shore period3.

Examples: q=8 pairs ring sizes 7 and9, stable dimensions6+8, exactly two 7-cycle shifts; q=32 pairs31 and33, stable dimensions30+32, two 31-cycle shifts; q=128 pairs127 and129, stable dimensions126+128, two 127-cycle shifts. If q=2^{2^r}, the large size is the r-th Fermat number, but this holds regardless of primality and cannot prove only five Fermat primes exist.

## Dictionary
The old 27-Frobenius/Paley cyclic bank, the Mersenne/Fermat opposite-residue picture, and the Rule90 overlapping Sierpinski triangles now have a literal trace-complement relation. Fermat's folded odd-cycle spectral divisor work is a closely analogous cyclic-shift dictionary; unlike a coarse eigenvalue mean this tracks every named reciprocal trace. This is not a Rule30 prize proof or a prime-gap conjecture result.
