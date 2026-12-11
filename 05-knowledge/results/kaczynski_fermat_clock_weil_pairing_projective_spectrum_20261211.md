# The polarized projective graph sees what a Fermat clock forgets

Euler's Fermat clock observation says that scalar Frobenius (chosen congruent to 2), doubling, and negation give the same disjoint marked clock on all nonzero directions of (Z/F_j)^2, regardless of the factorization. His auxiliary 5-return detects a proper fixed module at F_5. Here is an invariant that needs **no extra scalar**: keep the Weil pairing already carried by the polarized torsion. Its primitive-value graph recovers the entire factorization, not just whether a chosen scalar has a nontrivial fixed module. This is not a primality shortcut; it says precisely what information the relational enrichment retains.

## Marked object and exact graph

For odd N prime to the base characteristic, write V=E[N] over the algebraic closure with its Weil pairing. Use as vertices the cyclic direct summands of rank one in V (or primitive points modulo multiplication by a unit). Join two distinct vertices when the Weil pairing of their generators has exact order N. The order is independent of generator choices. Equivalently the two generators form a basis of V over Z/N, because in any symplectic frame the exponent of their pairing is their determinant. This definition is independent of a choice of generator for the roots of unity, and Frobenius preserves the adjacency relation since it takes the pairing to a unit power.

If N=product p^a, reduction to p-primary pieces and then modulo p makes the graph the categorical product of complete (p+1)-partite graphs with part size p^(a−1). A local projective line reduces onto P¹(F_p), each residue class has exactly p^(a−1) lifts (use the affine chart at that line), and two lines are adjacent exactly when their reductions differ. The product rule is adjacency in every factor. Thus the graph is N-regular and has N product_(p|N)(1+1/p) vertices.

## Spectrum and pairwise overlap

For one prime power the adjacency spectrum is
\[
 p^a\ (1),\qquad -p^{a-1}\ (p),\qquad 0\ ((p+1)(p^{a-1}-1)),
\]
where parentheses give multiplicities. This follows by splitting into constants, class-constant vectors of total sum zero, and intraclass contrasts. The adjacency operator of the categorical product is the tensor product, so the complete nonzero list is
\[
 \boxed{\lambda_d=\mu(d)\,N/d\quad\text{with multiplicity }d,\qquad d\mid\operatorname{rad}(N).}
\]
The remaining multiplicity is zero. The degree recovers N and the nonzero ratios recover rad(N) and its prime factors; valuations in N recover their exponents. In particular, for N>1 the graph is complete exactly for prime N. The squarefree-composite case adds axes, not just a change of total graph order.

There is also a pointwise overlap law. For vertices U,W let D be the set of primes at which their reduced lines differ. Their common-neighbor count is
\[
 N\prod_{p\in D}(1-1/p).
\]
Locally, each of the two equal or distinct forbidden classes deletes one whole part, and the local counts multiply. The product determines D uniquely: after cancelling primes common to two candidate subsets, their largest differing prime divides the denominator of exactly one side and cannot divide a numerator from a smaller prime. Thus equality of these one-number overlap measurements is exactly equality of the local collision pattern, even where edge/nonedge alone loses it.

## The actual sixth Fermat number

For N=F_5=4294967297, trial division verifies the two prime factors 641 and 6700417. Each has exact doubling order 64, since at every prime divisor of F_5 the 32nd power of 2 is −1. An appropriate scalar Frobenius yields the same 64-clock at both factors; nevertheless the pairing graph has distinct nontrivial negative eigenvalues −6700417 and −641, with multiplicities 641 and 6700417, and a positive eigenvalue +1 of multiplicity F_5. The prime-field template has only its degree and the negative eigenvalue −1. The first appearance of additional factors is thus already detectable by two-point integral pairings, even though no scalar-power read from the dyadic clock detects them.

The construction and factor recovery apply to any odd level; they do not rule out a later Fermat prime or produce a global arithmetic gluing object.
