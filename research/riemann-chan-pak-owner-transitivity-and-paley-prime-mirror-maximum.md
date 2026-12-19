# Two different maxima in the sevenfold mirror census

For two identical cyclic shores on seven labels, let S be their skew difference set and M the cross mask. The [owner tournament](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md) on the seven mirror pairs has the exact rule

    i → j  iff  1_S(j−i) = 1_M(−i−j)     (i≠j mod 7).

Indeed the arc at pair bits (0,0) is 1_S(j−i), whereas flipping only i changes it to 1−1_M(−i−j). The matching {i,j : −i−j=u} consists of three disjoint edges, so one mask-bit change reverses exactly that matching in the owner tournament.

## When the owner tournament is transitive

A source i in the owner tournament requires M to equal −2i−S away from −2i; membership at −2i is unconstrained. Thus masks admitting a source are precisely translates of −S or their one-point extension at the omitted diagonal. It suffices to check M=−S at weight 3: translations preserve the type, and at weight 4, shore swap negates and complements the mask, giving the same transitivity result. For S={1,2,3}, the degrees at M=−S in label order are (6,3,0,4,5,1,2). For S={1,2,4} they are (6,3,3,2,3,2,2). The first degree sequence forces transitivity; the second excludes it. Consequently the interval maximizers in the [three-offset mirror census](https://github.com/eliottcassidy2000/math/blob/aae5431980f65e9b986a47edd57d16b49025829f/research/chan-pak-sevenfold-mirror-spectrum-all-cross-masks.md) have a single odd-lift pair order, although they have 7,993 literal fixed paths. The Paley shores can never have a transitive owner tournament.

For the symmetric check at weight 4 one can also use the owner rule directly: reversing all directions replaces M by its complement, and a sink for M is the source for its complement. If M admits a source at weight 4 then M^c, after a translation, is S; for M=S the interval outdegrees are again all distinct and the Paley outdegrees are not. This follows also by the label map i→−i, which replaces M by −M and reverses the owner tournament.

## Paley's two Fano line families do not survive the prime sieve

Under the square-affine action on cross masks, the weight-3 orbit representatives and fixed whole-path counts are:
    
    representative    orbit size    stabilizer d    mirror paths    owner paths
    {0,1,2}                   21               1           7959             69
    {0,1,3}                    7               3           8085             45
    {0,2,3}                    7               3           7929             45

The two orbit sizes follow by applying x→a x+b, a in {1,2,4}, and the mirror counts follow from the seven-pair subset DP in the preceding note. Count owner paths by the same subset recurrence with a single vertex per pair and the displayed owner arc rule. The two Fano rows even have the same owner path count while their mirror counts differ.

By the [full symmetry prime sieve](https://github.com/eliottcassidy2000/math/blob/39c792aaf6d8d6eb64e6c4c8b959f96bfbd3a945/research/heraclitus-paley-pair-full-symmetry-tower-prime-sieve.md), a prime path count after the C7 quotient forces d=1, except possibly quotient 3 (not these counts). So the Paley maximizer at 8,085 is ruled out on symmetry alone. The maximum over masks that pass this necessary prime sieve is 7,959 (the smaller weights are at most 6,111; complementary weights have the same data). Independently, 7,959 is the true maximum fixed-orbit count when quotienting by the full ordinary group: divide the mirror counts by d, as in the [centralizer rule](https://github.com/eliottcassidy2000/math/blob/831a716d0d68ac37f3315d32fe2a67f81594d460/research/chan-pak-converse-folding-arbitrary-tournament-symmetry.md). Passing the sieve is not primality of the actual quotient.
