# Three-error parity banks for the 3+21 tournament shuffle

[Erdős's Golay readout](https://github.com/eliottcassidy2000/math/blob/0c2449f4fdfbddac670797a68c90d557e3fbe5c5/research/tournament_shuffle_boundary_golay_exact_parity_reads_20261215.md) injects the 3+20 and 3+21 transitive shuffle fibers into F₂^11 by fixed XORs of the cross arcs. It already settles one error. Here are the higher-distance costs.

**Exact even among arbitrary fixed binary reports:** three wrong replies need 22 reads, and three wrong plus one known erasure need 23. The same two lengths are optimal whenever the total distance requirement 2t+e+1 is 7 or 8 respectively. The faults are on the reported bits, not raw changes to the underlying orientation.

For the upper bound, take the 11 readout bits as coefficients of u(z), degree at most 10, and output the 22 coefficients of u(z)g(z), where
    g(z)=1+z+z^5+z^6+z^7+z^9+z^11.
These are distinct nonzero linear forms on the syndrome, hence all legal XORs of the same cross arcs (with public offsets if the initial orientation convention calls for them). Appending a total parity gives a 23rd distinct form. The length-22 image is the cyclic Golay code shortened in its last position, minimum distance 7, and the extension has distance 8. Direct XOR enumeration of the 2,047 nonzero inputs verifies distances 7 and 8 and that the 23 forms are nonzero and distinct.

For the lower bound, if M messages correct three faults at length 21, their disjoint radius-three balls require M(1+21+210+1330)≤2^21. This fails even for the smaller fiber M=1771. Padding to length 21 rules out every shorter length too. If distance 8 were achievable at length 22, puncturing one coordinate would leave distance at least 7 at length 21, already impossible.

**Two errors, separate native and syndrome-only scopes:** A [20,11,5] linear outer code gives 20 fixed arc XORs, and its parity extension gives 21 at distance 6. These lengths are exact if all reports are linear combinations of the 11 Golay reads. Indeed the legal syndrome set has more than half of F₂^11, so every nonzero element is a difference of legal syndromes. Thus the required distance is the full 11-dimensional outer code's distance. The [binary [19,11] bound](https://www.codetables.de/BKLC/BKLC.php?q=2&n=19&k=11) rules out distance 5 there, and puncturing at distance 6 gives the next lower bound. The [20,11,5 construction](https://www.codetables.de/BKLC/BKLC.php?q=2&n=20&k=11) was independently checked by shortening the stored [23,14] generator: 2,047 nonzero messages survive, with minimum weight 5. For unrestricted arc parities, the elementary sphere bound leaves the cost in {19,20} at distance 5 and {20,21} at distance 6; the syndrome argument does not eliminate the shorter native lengths.

This is a fixed nonadaptive readout on a known transitive-shuffle fiber, not the full tournament-matrix or Witt-source problem.
