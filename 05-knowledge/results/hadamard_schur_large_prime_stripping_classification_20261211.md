# Four-prime and higher Schur towers with a large final prime admit no new alias shapes

The [three-prime classification](https://github.com/eliottcassidy2000/math/commit/2b744415db65c42c5fcffbf86589abdffd3dcb7b) and [fixed-corner cutoff](https://github.com/eliottcassidy2000/math/commit/d2e1728961d6dd33b861be910822ab89f59a7224) give a classification for every circumference whose radical has four distinct primes and whose largest prime is at least 37: the primary harmonic is injective unless the three smaller primes are 2,3,5. In that case the only signed difference shape is the old order-30 packet, dilated by n/30. This covers four-prime supports that omit any of 2,3,5 in that large-prime region, not just the [radical-30q axis](https://github.com/eliottcassidy2000/math/commit/c86318b6600e6b675afa24ee52c02f0a36bedf12), which separately works even at its smaller primes.

More generally order the distinct primes p_1<...<p_k and suppose p_j>2^(j+1) for every j≥4. Then the same classification holds: only when the first three are 2,3,5 do aliases exist, and they are precisely dilates of the old packet. The thresholds are sufficient, not necessary.

## The stable budget passes a marked divisor frame, not just an observed root

For any squarefree B and integer H≥1, consider the following marked frame, without requiring rad(BH)=B:

    Phi_B(z^H) divides D(z);
    signed coefficients in {−1,0,1}, total mass and first moment zero;
    support span < BH and cost to the original common Fermi edge ≤ BH.

A Laurent monomial shift causes no problem, and preserves the two zero moments jointly. The original alias hypothesis at circumference n gives this frame for B=rad(n), H=n/B. Now suppose B=Cq with q prime not dividing C, and C has j prime factors. Split first by the physical residue modulo H. Each scaled block is a vanishing Cq pattern with cost at most Cq, using its own translated copy of the original common center. The fixed-corner argument under q>4·2^j forces its q relative-cyclotomic readings all to be zero; the proof needs only that local cost bound, not the prime factors of H. Reassembling preserves the stronger divisor

    Phi_C(z^(qH)) divides D(z).

Indeed each of the combined residues modulo qH now vanishes at a primitive C-th root in its own scaled variable. The same physical span, common center and global charges remain valid because C(qH)=BH. Thus the marked frame can strip primes successively. No operation takes a new Fermi median separately in each residue and asks its shifted first moments to cancel afterwards.

## Why the three-prime ending applies to an arbitrary scale

The known three-prime proofs are already frame proofs. This is essential: merely knowing primary injectivity for a field radical whose scale has no foreign factors would not by itself justify this step.

- For three odd primes the mixed relative readings are excluded by the occupation bound (and the exact 105 check), all before balancing the masses. The remaining odd two-prime fibers cannot meet the two moment constraints at the original scale. Their separation parameter is the actual fiber stride, and the proof only needs the stride times the base circumference to equal the occupation budget.
- For an even base 2pq, p≥5, the [small-prime-ratio proof](https://github.com/eliottcassidy2000/math/commit/6754e1e9e29ce60d89d02b9ab81bf38bb7f4e68c) first applies just to the individual scaled blocks after divisibility. Its 70 case has a single affordable mixed block with odd mass; otherwise the physical two-prime exclusion applies at the new stride. Neither alternative uses the prime support of H.
- For 6q with q≥7, the [6q proof](https://github.com/eliottcassidy2000/math/commit/9d834233a7fff9cd068e362408d5f17d2c771a2d) similarly either reaches two-prime fibers or isolates one 42 block, whose scaled mass and first moment therefore vanish; the finite local exclusion applies.
- For B=30, the [short-relation proof](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) uses only Phi_30(z^H) divisibility after its initial split. The at-most-three occupied block argument forces one block, then gives P(z^H) up to sign and shift, where P=(z−1)^2 Phi_30.

At B=30 this shape has cost exactly 26H about a compatible Fermi median and mass and first moment zero. It is a physical stable collision at winding 13H by the Fermi completion, and no earlier one exists among these classified circumferences. At the original circumference the harmonic-5 gap remains |P(exp(2πi·5/30))|=5 because H=n/30; neither scaling nor translating the packet changes the magnitude. This is about signed stable Schur inventories, not raw Rule 30 evolution.

This turns the four-prime problem into a finite set of remaining *radicals* with largest prime ≤31 (excluding the already closed 30q family), not an infinite collection of power towers. The same stripping identity allows a larger classified basis, such as 30q, to be used as an ending frame for additional well-separated primes.
