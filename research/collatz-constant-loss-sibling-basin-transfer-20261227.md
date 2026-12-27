# Constant-loss basin counting comparison on every Collatz cylinder

This strengthens the [bounded-cylinder connector theorem](https://github.com/eliottcassidy2000/math/commit/f74a75ff3ab88f7db832cf80e26a898a8b2c5d88) and its [Fourier-shortened phase bank](https://github.com/eliottcassidy2000/math/commit/aaa68b93a12004ac85233b178551e68484c868c8).

For any eventual-orbit class S (membership unchanged on a positive forward step or positive predecessor), the 3-coprime part S_* obeys the exact constant comparison S_*(5X)≥S(X)/2. Indeed, leave each 3-coprime input unchanged. For a 3-divisible input n=2^v z with odd z, use its sibling n'=2^v(4z+1). Then 3∤n', n'≤5n, and the dyadic valuation v is recoverable from n'. Thus different inputs on that shore give different outputs. Their futures agree because for odd z the three shortcut steps
```
4z+1 → 6z+2 → 3z+1 → (3z+1)/2 = T(z)
```
are legal, so the sibling belongs to the same eventual class. Together the two shores have multiplicity at most two. Unlike using the first odd image alone, this construction retains the original dyadic valuation.

Combine with the bounded connector for every fixed nonempty compatible progression/finite-prefix cylinder C. There are A_C,B_C>0 and at most a finite bounded-exception term such that
```
S_C(B_C X) ≥ S(X)/A_C − O_C(1).
```
The opposite bound S_C(X)≤S(X) is immediate. These are **constant-factor counting-function comparisons after constant rescaling**, not just exponent comparisons. The matching upper comparison does not establish a fixed asymptotic density in C.

If S is nonempty, it has a 3-coprime member a (use the same sibling). Every positive predecessor of a belongs to S. Consequently [Krasikov–Lagarias Theorem 6.1](https://websites.umich.edu/lagarias/doc/krasikov.pdf) alone gives S(X)≥X^0.84 for sufficiently large X. The stronger numerical exponent in that paper is no longer needed to absorb a logarithmic loss. We obtain S_C(X)≫_{C,a} X^0.84 in **every** nonempty compatible cylinder. Thus the ordinary terminating class is polynomially plentiful in every cylinder. A hypothetical nontrivial cycle basin or divergent class would also be polynomially plentiful in every cylinder. A density-one or no-divergence theorem does not follow.

The exact retained sidecar is v₂(n), not only a residue of the first odd image. This is the same kind of named-lift distinction as the archived [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) and [no-carry tile blockers](https://github.com/eliottcassidy2000/math/commit/6c003c81d3a90bf2a7abc602970dbb3c68a59a9c). Direct algebra proves the sibling map, so the constant comparison does not require numerical evidence beyond the previously established connector.
