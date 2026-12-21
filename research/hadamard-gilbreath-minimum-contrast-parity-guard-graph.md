# The third palette has the same parity-guard graph

The [two short seven-switch palettes](https://github.com/eliottcassidy2000/math/blob/8b1fd46b09ed4cb40aae32424044d087ab659ad9/research/lagrange-gilbreath-seven-guard-parity-matching-dictionary.md) have the same labeled optional-guard graph. The [shortest minimum-apex-contrast palette](https://github.com/eliottcassidy2000/math/blob/02f4f1c4887660ce694cc2609518b9ac87a5211e/research/hadamard-gilbreath-undilated-switch-bank-dickson.md), (1152,1158), does too, despite its much larger span and different color primes. Here the apex contrast is only six. The result concerns only the seven optional holes, not the background composite cover or primality.

Work in half-addresses with stride S=1155 and midpoints iS+576, iS+579. The fixed desired sites are jS for 0≤j≤7 and 7S+576. Same-type sharing requires a prime dividing S or a difference of indices no greater than six, so it is confined to 3,5,7,11. At 3 all three site types coincide in residue. At 5,7,11, the three types are distinct: the tail always protects type A, and any selected B protects type B; the all-B missing word is the exception and costs one prime.

At every other prime, an A hole at i and B hole at i+d can share a guard only at a prime dividing dS+3. The complete list of legal prime choices after testing the fixed desired sites is

    d     −6   −4  −2   +2   +4     +6
    p   2309   19 769  257  23,67 2311.

For an odd d, all candidate primes are blocked at all admissible index positions by the fixed sites. For even d, the displayed colors work at every admissible index. The table is finite trial division followed by checking whether iS+576 coincides with jS or 7S+576 modulo p. None of the legal colors is at most six or divides S, and none divides the midpoint separation 3. Consequently no other selected midpoint shares the hole's residue. All six displacements have different colors (choose 23 for +4); the two parity shore matchings therefore use the same distinct-color argument as for the short palettes. Thus for every nonexceptional word the exact optional guard count is 7−min(A_even,B_even)−min(A_odd,B_odd). A direct residue-mask minimization on all 128 words also gives 1,36,60,28,3 words requiring 1,4,5,6,7 guards respectively, agreeing *word by word* with the short palettes.

The three palettes preserve the same parity incidence, but not the same arithmetic cost if guards are restricted by prime size. In particular the extreme displacements of the third palette use 2309 and 2311, so the coincident abstract matching law does not transfer any of the short-palette small-wheel cutoff certificates.
