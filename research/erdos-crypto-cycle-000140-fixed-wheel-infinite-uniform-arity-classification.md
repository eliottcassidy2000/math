# 000140 — exactly which fixed wheels admit infinitely many uniform arities?

Cycle 207/223. Independent arithmetic, following the exact arity 3/4/5 classifications. Fix n and vary d. Call d uniform when the unit d-multiset sum count is constant over parity-compatible targets.

The full classification of wheels admitting infinitely many uniform arities is:
* n=2^e, any e≥0;
* n=2^e p, p odd prime, with m=2^max(e−1,0) < p−1.
Every other n admits at most finitely many uniform arities; explicit bound below. In the infinite family with one odd prime, the EXACT allowed arities satisfy d mod p>m, and additionally d odd if e≥2. In the powers of two family d odd suffices and is necessary for e≥2; for e≤1 all d work.

Proof. For odd p|n the primitive conductor-p coefficient is
A_p(d)=[z^d](1−z)^m/(1−z^p)^m, m=φ(n)/(p−1).
Write d=pℓ+r, 0≤r<p. This is the polynomial in ℓ
Σ_(0≤j≤m, j≡r mod p) (−1)^j binom(m,j) binom(ℓ−(j−r)/p+m−1,m−1).
The generalized binomial polynomial has the right zero for the first small ℓ values: the upper argument is still nonnegative, and falls below m−1 exactly for a term whose shift is too large.

If m≥p−1 the sum has at least one term in every residue. Distinct translates of a polynomial of degree m−1 are linearly independent whenever their number is at most m. Indeed the leading coefficients of successive degrees are a triangular transformation of the power moments of the translation shifts; the first k rows give the Vandermonde matrix for k shifts. Here the number of terms in each residue is at most floor(m/p)+1≤m. The polynomial is therefore NOT identically zero on any residue. At most p(m−1) nonnegative arities can make A_p(d)=0. Thus this one conductor already gives a finite bound on all uniform arities, independently of all other factors.

If n contains two distinct odd primes p<q, then m≥q−1≥p−1. If p²|n then m≥p. Otherwise n=2^e p and m=2^max(e−1,0). If this m is below p−1, each residue r≤m has exactly one term, nonzero for every ℓ≥0, while every r>m has none. For e≥2 even d is impossible by the conductor4 obstruction of 138, and odd d kills every higher binary conductor by the conductor ceiling of 136. Then p and possibly 2p are the only remaining nontrivial conductors. This proves both the necessity and sufficiency, including infinitely many compatible odd arities by CRT with parity.

## Examples of information budgets
n=2^e p permits indefinitely growing uniform arities iff the binary multiplicity m is smaller than p−1. At p=17, e≤4 works, e=5 gives m16 and no infinite family. At p=257 the threshold is e≤8, while e=9 fails. At p=65537 it is e≤16. These are exact power-of-two gates at Fermat-prime sizes, but they do NOT imply finiteness of Fermat primes. For a large wheel with several odd prime factors, a fixed low conductor forbids uniformity at all but finitely many arities. It is the binomial translate rank, not the full size n, that sets this obstruction.

Roots:
* [Shifted valuation gluing Vandermonde Smith constant](./shifted-valuation-gluing-vandermonde-smith-constant.md): exact dependence on actual shift labels.
* [Gilbreath fixed wheel eventual periodic defect](./gilbreath-any-fixed-wheel-eventual-periodic-defect-law.md): a fixed wheel can have eventual repetitive behavior, but here it cannot be uniform at unbounded degrees once a conductor saturates.
* [Littlewood quasipolynomial bit-reverse height](../05-knowledge/results/littlewood_gilbreath_quasipolynomial_bit_reverse_height_20261212.md): nested arithmetic levels have a literal polynomial cost.
* Hadamard's eventual-polynomial Gilbreath prefix has a peer contrast: a polynomial in a length parameter can retain exactly the forbidden finite values.

The finite-arity bound is unconditional modular arithmetic, not a bound for consecutive primes or a proof of Andrica.
