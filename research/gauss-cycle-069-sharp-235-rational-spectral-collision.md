# Cycle 069 — sharp Galois parity compiler for 2,3,p spectral reads

Manifest 000069 title only from pinned archive; independent pure Frobenius/Lucas spectral algebra, not operational cryptography. Roots: [Moore57 discriminant Gauss sums](https://github.com/eliottcassidy2000/math/commit/d1a81938b3367261397288a676f2b12f4582ca58), [marked gcd edge quadratic character](https://github.com/eliottcassidy2000/math/commit/a818c32d393ad583e71cacdeec36c982718ed551), [signed Gilbreath tensor](https://github.com/eliottcassidy2000/math/commit/3030f90540831426bd382173f2a430b5b75eab5e). Solves exact minimum left open in 068 for the prime menu 2,3,p and all two-read menus 2,p.

Let S be any nonempty set of distinct odd primes and d set {2} union S. For p in S put chi_p quadratic character, zeta_p primitive pth root, G_p=sum_(k=1)^(p-1) chi_p(k) zeta_p^k. Write G=product G_p, M=product p, qstar=G²=product ((-1)^((p-1)/2) p)=+/-M. Define signed multiplicity on roots
   x(epsilon,k)=epsilon G product zeta_p^(k_p),
   sign(epsilon,k)=epsilon product chi_p(k_p),
epsilon=±1, all k_p nonzero mod p. The positive and negative multisets have degree N=product (p-1). Their monic polynomials are integer, distinct, and every powered spectrum at depth 2 or any prime in S agrees.

Proof: CRT guarantees all roots distinct, and sign sums vanish in each active coordinate (epsilon by cancellation, p by quadratic character sum). The exact multidepth tensor criterion of 068 establishes equal reads. Galois automorphism zeta_p->zeta_p^u_p sends G_p->chi_p(u_p)G_p (direct reindexing), hence epsilon->epsilon product chi_p(u_p), k_p->u_p k_p. These two sign changes cancel exactly. Therefore each multiset is Galois invariant and consists of algebraic integers, giving monic integer polynomials. They are negatives of one another's spectra and distinct by disjoint signs. The Gauss identity G_p²=chi_p(-1)p follows from conjugation and |G_p|²=p (orthogonality), so absolute values are all sqrt(M).

For a single odd p the cycle 067 lower bound n>=p-1 is exact by this construction. For S={3,p}, p>=5, cycle 068 lower bound is n>=2(p-1), attained by this construction. Thus every depth triple 2,3,p has exact first rational collision degree 2(p-1). In particular 2,3,5 first fail at rank8, not32 (32 was minimum constrained to a rational representative coset). For S={3,5}, N=8, qstar=-15. One explicit polynomial:
 X^8+15X^7+120X^6+675X^5+2925X^4+10125X^3+27000X²+50625X+50625,
and the other is P(-X). They have identical powered spectra at 2,3,5, but first trace ±15. This is a complete integral marked-coset construction.

Direct exact coefficient recipe: positive roots are G product [chi_p(k_p) zeta_p^k_p], so ordinary trace at exponent h is
  if h even: qstar^(h/2) product_p (p-1 if p|h else -1);
  if h odd: qstar^((h+1)/2) product_p chi_p(h).
Negative polynomial takes (-1)^h times these. All multiples of any read d have identical traces; T_1=qstar nonzero. Newton recurrence constructs exact integer coefficients. Checks S={3},{5},{3,5},{3,7},{3,11},{3,5,7} (degrees2,4,8,12,20,48), all selected powered traces equal. The roots have common Weil-like modulus sqrt(M), but M has multiple prime factors and is not the size of a finite field. No assertion that these are ordinary elliptic/abelian-variety Frobenius spectra at a single prime. For larger S construction gives upper bound product(p-1); global minimum otherwise remains open.
