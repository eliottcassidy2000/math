# Antiperiodic Christoffel repairs cannot close a positive 3x+1 cycle

2026-12-22. A restricted, infinite family of genuinely unbalanced cycle words is excluded. This is not a proof of the Collatz conjecture. It extends the balanced-word exclusion noted in [Principia Collatz research notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md) and the archive's [3-smooth balanced ladder](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-4716-balanced-collatz-cycles-are-three-smooth-ladders-and-are-free.md).

## 1. A simultaneous signed order obstruction

Take coprime p,q, p>=3, with D=2^p-3^q>0. Both 2 and 3 are units mod D. Choose integers r,a with pr-qa=1, and put z=2^a 3^-r mod D. Then

    z^q=2^-1, z^p=3^-1 mod D.

**Lemma.** If g divides D and z^m=-1 mod g for some odd m, all its prime factors must lie in the following classes modulo 24 (there is no prime 2 or 3):

    p mod 2   q mod 2     prime factors of g
       0         1            1, 11
       1         1            1, 19
       1         0            1, 7

In particular D/g is respectively congruent to one of {13,23}, {5,23}, {17,23} modulo 24. Thus D/g>=13,5,17 respectively. In no case can g equal D.

Proof: raising the two unit relations to m yields 2^m=(-1)^q and 3^m=(-1)^p mod g. At each prime l|g, the order of 2 (resp. 3) is odd for positive sign and has 2-adic valuation exactly one for negative sign. If q is even, 2 is a square mod l, so l=1,7 mod8. If q is odd, its order has v2=1; when l=1,5 mod8 it must be a square, excluding 5, while l=3,7 mod8 require a nonsquare, excluding 7. Hence l=1,3 mod8. If p is even, 3 is always a square. If p is odd, it is a square at l=1 mod8 and a nonsquare at l=3,7 mod8, because the corresponding v2(l-1) is at least three or exactly one. Quadratic reciprocity for 3 gives the table by CRT. The excluded parity 0,0 contradicts coprimality.

At p>=3, 2^p mod24 is 16 for p even and 8 for p odd; 3^q is 3 for q odd and 9 for q even. Thus D is respectively 13,5,23 mod24. Each table's two prime classes form a multiplicative subgroup of order two mod24. Dividing D by g gives the asserted residual classes. QED.

This is a simultaneous prime-by-prime obstruction; checking the two clocks separately or forgetting the order's 2-part would not give it.

## 2. Exact repair polynomial

Use the accelerated odd-step chart with q positive valuation counts, total p, and balanced prefix exponents A_i=floor(pi/q). Write r_i=pi mod q. Since gcd(p,q)=1 these ranks are a permutation of 0,...,q-1, and

    3^(q-1-i) 2^A_i = 3^(q-1) z^r_i mod D.

The balanced carry is consequently a geometric sum with (1-z) sum_(j=0)^(q-1) z^j=1/2 mod D.

Consider modifications of individual noninitial prefix exponents: raise by one at ranks q-k for k in U⊂{1,...,K}, and lower by one at ranks j in L⊂{1,...,q-1}, disjoint from the raised ranks. Assume the resulting word is legal (all consecutive prefix differences are positive, with endpoint A_q=p). Use z^q=1/2 to replace high ranks. If C' is its carry, then

    2(1-z) z^K C' / 3^(q-1)
       = P(z) mod D,

    P(Z)=Z^K+(1-Z)[sum_(k∈U) Z^(K-k) - sum_(j∈L) Z^(K+j)].

Since all factors on the left are units mod D (including 1-z by the balanced geometric sum, whose product with 1-z is 1/2), gcd(D,C')=gcd(D,P(z)).

**Corollary.** If this integer repair polynomial divides Z^m+1 for any odd m, the resulting word cannot close a positive 3x+1 cycle. Indeed with g=gcd(D,C'), the polynomial relation implies z^m=-1 mod g. The lemma forces g<D and bounds the least positive odd parameter d=D/g of an integer 3x+d cycle by the sharper parity-specific bounds above. The ordinary affine cycle identity is D x=d C', so for d=1 the missing divisor is fatal.

This uses no numerical search and works for any legal repaired word with that algebraic certificate.

## 3. Infinite families of literal adjacent swaps

Assume q<p<2q and s=p-q. Let K>=2 be any even integer with 2K<min(s,q-s). Choose

    U={2,4,...,K}, L={1,3,...,K-1}.

All swaps are legal and disjoint. At a high rank r>=q-K, the two adjacent valuations are 1,2, permitting a prefix increase (swap to 2,1). At a low rank r<=K-1 the two adjacent valuations are 2,1, permitting a decrease. To check this, the incoming valuation is 1 iff r>=s and the outgoing valuation is 2 iff r>=q-s. Adjacent indices have ranks differing by s modulo q; all repaired ranks lie in a cyclic interval of length <2K, so the strict condition on min(s,q-s) excludes adjacent repaired indices. None is rank zero. Accordingly each swap affects only its own two neighboring valuations. The resulting necklace is unbalanced: every balanced rooted representative at this slope is a lower mechanical word with a nonnegative intercept t/q, whose prefixes never fall below the floor prefixes, while these repairs include a decrease.

The polynomial simplifies exactly to

    P(Z)=1-Z+Z²-Z³+...-Z^(2K-1)+Z^(2K)
        =(Z^(2K+1)+1)/(Z+1).

Indeed the prefix-sum coefficients of P-Z^K are +1 at even degrees below K, zero on the intervening odd degrees, and -1 at odd degrees above K. Thus it has the required divisor property for odd m=2K+1. **All these arbitrarily large even-size multi-swap families are excluded as ordinary positive Collatz cycles, uniformly in p,q,K.** There are slopes arbitrarily close above log2(3) satisfying the strict rank condition at arbitrarily large q; p,q may for example be chosen coprime by taking q prime and p=ceil(q log2(3)).

Small controls requiring no strict large-spacing bound when legal:
* one increase at rank q-1 yields P=1 (using K=1): the next balanced intercept, no denominator reduction.
* one increase at rank q-2 or one decrease at rank 1 yields, up to monomial unit, Z²-Z+1=Phi_6. The prime-power bound gcd(D,C') divides gcd(2^6-1,3^6-1)=7. It is 7 exactly when 7|D and p is odd (then q is even and z has order six mod7), otherwise 1. This is an exact one-swap denominator census.
* the two-swap pattern U={2}, L={1} yields Phi_10. Its gcd divides gcd(2^10-1,3^10-1)=11. The general table excludes full denominator divisibility whether or not that local factor appears.

## Three archived mechanisms plus a concurrent-agent bridge

* [October Christoffel 3-smooth ladders](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-4716-balanced-collatz-cycles-are-three-smooth-ladders-and-are-free.md) provides the actual adjacent transposition carrier, here extended past balanced intercept changes.
* [December Farey residue repairs](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/farey_collatz_residue_repairs_20261201/README.md) identifies one prefix term per adjacent transfer and the common exponent lattice. The coprime clock z uses that exact lattice rather than mere real slope closeness.
* [Fermat signed idempotent squareclass/rail packet](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/fermat-signed-idempotent-squareclass-and-rail-packet-sieve.md) retains the actual local squareclass at each odd prime and the simultaneous signed choices. Here the same discipline eliminates the antiperiodic closure by both order signs and the global residue of D.
* [Ramanujan's formal one-lap cyclotomic rigidity](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/collatz_one_lap_cyclotomic_rigidity_20261210.md) separates formal cyclotomic factors from actual physical word repetition. Here the cyclotomic identity on the repair polynomial yields a contradiction for the real ordinary integer affine denominator, not just formal factorization. Neither result implies the other in general.

No restriction is claimed for generic unbalanced words whose repair polynomials lack this antiperiodic factor certificate, or for noncoprime total clocks, divergent orbits, or Gilbreath.
