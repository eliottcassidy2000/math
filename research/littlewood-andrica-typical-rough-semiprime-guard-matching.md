# Almost every real Andrica interval already has a very large rough-semiprime star bank

Fermat's inverse Jacobsthal observation forces ≫p^(1/4) loglog p distinct extra prime guards in any failed Andrica interval, at roughness y=p^(1/4)√log p. Its factor graph splits into semiprime stars and a linear triprime hypergraph. Here is a stronger control of what this necessary condition can and cannot distinguish: **the semiprime bank alone is already much larger at almost every prime start, including essentially all starts known to satisfy Andrica.** The proof uses actual primes, not a random wheel.

## Theorem (published Jia input)

Fix 1/4<α<9/19 and A,D>0. For X→∞, all but O_(α,A,D)(X/(log X)^A) primes p∈[X,2X] have this property: in the open Andrica interval (p,(√p+1)^2) the rough semiprime graph contains a disjoint star bank centered at **all but at most (log X)^(-D)** fraction of the primes r∈[X^α,2X^α]. Every such center has ≫_(α) X^(1/2−α)/log X distinct prime leaves q. In particular:

    centers ≥ (1−o(1)) X^α/(α log X),
    semiprime edges ≫ √X/(log X)^2,
    transversal (minimum prime-factor cover) ≥ (1−o(1)) X^α/(α log X).

All r and q exceed y for sufficiently large X. The last inequality concerns only this actual subset of semiprimes and so survives adding every rough triprime. Taking α=.47 yields a polynomially stronger bank than the inverse Jacobsthal requirement in generic good intervals. It does not assert all intervals contain this bank or exclude genuine Andrica failures.

## Proof: lift the almost-all short interval theorem down each named factor row

Use Chaohua Jia, Almost all short intervals containing prime numbers, Acta Arith. 76 (1996), 21–84, [primary paper and theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa76/aa7613.pdf), [journal record](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/76/1/109022/almost-all-short-intervals-containing-prime-numbers). For fixed sufficiently small ε>0, and arbitrary fixed B, outside O_B(N/log^B N) integer n∈[N,2N], the interval (n,n+n^(1/20+ε)] has ≫n^(1/20+ε)/log n primes.

Choose θ=1/20+ε strictly below (1/2−α)/(1−α), possible exactly when α<9/19. Partition [X,2X] (and one extra bin past the end) into consecutive intervals I_j of length H=√X/4, using half-open bins. For any p∈I_j, I_(j+1) is entirely in the open Andrica interval, apart from irrelevant boundary conventions; its right endpoint is ≤p+2H< p+2√p. All its composite products exceed p.

Fix a prime center r∈[X^α,2X^α]. The divided interval J=I_(j+1)/r has length ℓ=H/r≍X^(1/2−α), and all such divided intervals lie in a fixed finite union of dyadic ranges at scale M=X^(1−α). This is uniform in r. For integers n in the first half of J, the full short interval [n,n+n^θ] lies inside J for large X because M^θ=o(ℓ).

Call a bin bad for that r if more than half the integer starts in the first half of J are Jia-exceptional. The disjointness of J intervals and the bound O_B(M/log^B M) on exceptional integer starts imply

    #bad bins for each r = O_B((M/ℓ)/log^B M)
                         = O_(α,B)((X/H)/log^B X).

In a nonbad bin, at least a constant multiple of ℓ starts contribute ≫ M^θ/log X primes each. Each particular prime q can be counted at most O(M^θ) times (by the distance of n below q), so double counting yields #prime leaves in J ≫ ℓ/log X. This is why a theorem on much shorter windows is strong enough to lower-bound the *entire* star degree, rather than merely produce one edge.

Let R be the prime bank of centers, cardinality (1+o(1)) X^α/(α log X). Summing the bad-bin bound over r∈R, at most O_(α,B)((X/H)/log^(B−D) X) bins are bad for more than a log^(-D) fraction of R. The total number of integers in these bins is O(X/log^(B−D) X); choosing B≥A+D+2 makes the same bound valid for exceptional prime starts, without incorrectly treating a measure-null set as a prime-null set.

For every remaining p, rq in the next bin is a distinct-prime semiprime. Since r≪√p≪q, stars centered at different r have disjoint leaves: if a common q occurred, the two products would differ by at least 2q>2H. Each product has a unique factorization. One representative edge from each star is a matching in the factor graph: every prime-factor hitting set must take at least one vertex per edge. Exactly one guard per center suffices for the stars themselves. Summing the star degrees completes the theorem.

## Two newer exponents and the control interpretation

- The same argument with the [Guth–Maynard Corollary 1.4](https://arxiv.org/abs/2405.20552), published [Annals of Mathematics 2026](https://annals.math.princeton.edu/2026/203-2/p06), gives the corresponding asymptotic primes-in-divided-intervals input for θ>2/15 and α<11/26. This supplies an independent modern zero-density route.
- Runbo Li's [2025-revised preprint, Theorem 1.1](https://arxiv.org/html/2407.05651v6) reports the analogous lower bound at θ>2/43; adopting that preprint gives α<39/82≈.47561 with the same proof. The theorem above uses the older published Jia range; the stronger exponent is explicitly dependent on the preprint.

By applying Jia to the *undivided* next bin, the same exceptional-bin argument shows that all but O_A(X/log^A X) prime starts also have an actual prime in their Andrica interval. Thus the huge guard matching is not a rare surrogate of a failed gap: it is true overwhelmingly often **together with a successful gap**. The selector/transversal lower bound and star-forest structure cannot alone discriminate the missing prime. A decisive arithmetic advance must impose joint *coverage* of every rough survivor, or control the prime-vs-semiprime split within a particular named interval, not bound the overall number of distinct large witnesses by the Jacobsthal price. This is a genuine obstruction to that proof strategy, not a disproof of Andrica.

## Archive bridges

- [rough composite odd interval collision](https://github.com/eliottcassidy2000/math/blob/main/04-computation/rough_composite_odd_interval_collision_thm3426.py): disjoint named factor rows, now lifted by an actual prime interval theorem.
- [Sierpiński 78557 signed guards](https://github.com/eliottcassidy2000/math/blob/main/research/sierpinski-78557-172-signed-guards.md): a cover requires every target hit; many distinct guards alone do not supply coverage.
- [Gilbreath actual positive divisibility triangles](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-actual-prime-positive-divisibility-triangles.md): distinguish actual named prime addresses from global admissible residue frequencies.
- Fermat's new Jacobsthal inverse and star/linear-triple factor geometry supply the necessary condition; here the fixed factor quotient yields a control family of actual, typically good prime-started intervals carrying much bigger semiprime stars.
