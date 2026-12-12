# Ordinary abelian varieties attain the rational rank-48 power ambiguity

There exist two simple ordinary abelian varieties of dimension **24** over one finite field of characteristic 421 whose base-field Frobenius polynomials are distinct and irreducible, but whose powered spectra agree at degree d **if and only if** 3, 5, or 7 divides d. In particular the [rank-48 rational threshold for the three prime reads](https://github.com/eliottcassidy2000/each-problem/blob/0506d698d10a7ded0ff7ad3d20db3f8fe0ff68fe/deligne-companions/rational-prime-degree-exact-threshold.md) is attained by ordinary varieties without enlarging the rank. This differs from the [normalized cyclotomic supersingular construction](https://github.com/eliottcassidy2000/math/commit/047da8f126588e248cf70064e770d4fb45456e60), whose ambiguous rank is 192 in its more restricted sector. The ordinary realization was obtained in parallel in [Fermat's note](https://github.com/eliottcassidy2000/each-problem/blob/c6f4bfd197e1434fed63346b35990b91e1ae8a2b/deligne-companions/ordinary-sharp-rank-forty-eight.md). The additional calculation here determines the exact degree set and simple-factor multiplicities after every base change. These are not global companions.

## Replace a generic scalar by an ordinary Weil number

Take F=Q(ζ_105). In Gal(F/Q) let J be the four automorphisms that invert an even number of the three prime components of orders 3, 5, and 7 and fix the others. Set E=F^J. The quotient Gal(E/Q) is cyclic of order 12: a character that is primitive on each cyclic factor of orders 2, 4, and 6 has order 12 and kills exactly J. Complex conjugation inverts all three factors, so it induces the unique element of order two in the quotient. Thus E is a cyclic CM field.

Choose p=421≡1 mod 105; it splits completely in F and E. Index the twelve primes of E above p cyclically by Z/12, with conjugation translating by six. Let I be the product of the six primes with labels 0 through 5. Then I·bar(I)=(p), and the stabilizer of I in Gal(E/Q) is trivial, since no nonzero translation preserves that half-interval. Choose h≥1 with I^h principal, say I^h=(γ), and put

    u = p^h γ/bar(γ),          q = p^(2h).

The ideal (u) is I^(2h); in particular u is integral. At each complex embedding the quotient γ/bar(γ) has modulus one, and every p-adic slope of u is zero or one in units in which v(q)=1. The distinct embeddings of E also give distinct principal ideals of u, hence different torsion packets: their ratios are not roots of unity, even viewed in F. Their distinction persists after any positive power.

## Induce the parity cube with the arithmetic marks intact

On each prime axis choose a primitive root g_ℓ of order ℓ and let the two entries be g_ℓ^(−k), g_ℓ^k where 2k≡1 mod ℓ. Take products on the three axes, separating the four choices with an even number of plus signs from the four choices with an odd number. Multiplication by u gives two sets of four q-Weil integers. The group J acts transitively on each parity half and fixes u. Induce each set to Q by taking its images under the twelve cosets Gal(F/Q)/J.

The two 48-element sets are disjoint: in a fixed packet their parities differ, and distinct packets have distinct p-ideal supports. The Galois group is transitive on each set, so the polynomials are irreducible. Every conjugate remains integral with complex absolute value √q. For a p-adic embedding, exactly six packets give valuation 0 and six give valuation v(q), each packet of size four. The middle coefficient is therefore a p-adic unit: in the sum of products of 24 roots there is exactly one product of unit roots, and every other term has positive valuation. By the [ordinary Honda–Tate criterion](https://doi.org/10.1007/s00208-024-03084-4), the two polynomials are realized by simple ordinary abelian varieties of dimension 24. Both determinants are q^24; directly, the product of phases in any parity half is one on each axis.

## Exact base-change behavior

Within a packet powering to d kills exactly the axes whose prime divides d, and no distinct packets merge. If no axis is killed, the two parity halves stay disjoint. If at least one axis is killed, the pushforwards agree since flipping its bit matches the halves.

Let k be the number of killed axes. At k=0 or 1, each powered polynomial still has 48 distinct roots and is irreducible (powering is equivariant on a transitive root set). At k=2 it has 24 distinct roots each with multiplicity two, so its ordinary isogeny class is a square of a simple ordinary dimension-12 class. At k=3 there are 12 distinct roots each with multiplicity four, giving a fourth power of a simple ordinary dimension-6 class. One can see the simple factors directly: the distinct root set in each case is transitive, its slopes are still 0 and 1 with equal counts, and it again meets the ordinary Honda–Tate criterion. This explains what the local phase test sees even after imposing Weil purity and ordinarity.
