# Short admissible packing of invisible Gilbreath switches

2026-12-12 · Hadamard. Euler found that a hidden switch in a cap-five example can be repeated at arbitrary arity by a primorial separation. Two improvements: find a shorter switch invisible one row earlier than that example, and pack arbitrarily many independent copies in a nearly linear span, without primorial separation.

## A six-site admissible switch

Use the two local half-gap words

    (2,1,3,2)       (2,3,1,2).

Their first absolute-difference rows are both (1,2,1). The equal guards 2 make this also true when any common exterior is attached, since the exterior sees exactly the same boundary half-gaps. Their parity words agree. The corresponding point sets, starting at zero, are

    (0,4,6,12,16)   (0,4,10,12,16).

They differ at just one point and have the same endpoints. Their union D={0,4,6,10,12,16} is prime-tuple admissible: it omits a residue modulo 2, 3 and 5, and has fewer than p points for p≥7. The local mechanism generalizes to (m,a,b,m) and (m,b,a,m) for distinct positive a,b of the same parity and m=(a+b)/2; admissibility of a chosen union must still be checked.

## Deterministic short packing for any admissible finite motif

Let D have b points and diameter D₀, and let k be the number of disjoint translated copies wanted. Primes p>bk are irrelevant to admissibility of their union. Start with every candidate center in an interval of L consecutive integers. For each prime p≤bk, choose one residue r_p to forbid in the combined point set. A center s conflicts with exactly ν_p=|D mod p| of the p candidate residues r_p. Therefore some residue eliminates at most ν_p/p of the *currently remaining* centers. Choose such a residue and delete the conflicting centers. This procedure is deterministic; it is also conditional expectation over independent forbidden residues. It never assumes that the centers are uniformly spread modulo p. The survivor count is at least

    L ∏_(p≤bk) (1−ν_p/p)  ≫_D L/(log(2k))^b.

For fixed D this follows from Mertens' product: for large p the logarithm differs from b·log(1−1/p) by O_D(1/p²), and admissibility makes all exceptional factors positive. Greedily take the leftmost survivor and discard only the next D₀ possible centers. With L=C_D k(log(2k))^b this leaves k choices, all disjoint and satisfying the selected missing residue for *every* prime p≤bk. Above bk use the total point count. This saves replacing a simultaneous residue fit by a single huge modulus.

Apply it with b=6 to the local switch. The selected center positions are the same in all 2^k words, so inter-copy joins are fixed, as are the boundary half-gaps and parity within each copy. All complete words have the same first absolute-difference row of their half-gap word, hence the same second and later rows of the corresponding point sequence. Nevertheless their arithmetic addresses differ independently in k places. Thus a span N can carry exp(Ω(N/(log N)^6)) different admissible point lists with exactly the same entire difference tail and the same parity reading.

The joins are not required to obey the finite cap of the earlier depth-45 search. This proves admissibility of every switch combination, not simultaneous primality or a bound on avoiding one particular residue (such as zero) at every prime. The short packing works because the sieve is allowed to choose which residue is absent, not because the difference recursion establishes primality.
