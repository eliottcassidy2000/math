# Exact distance from uniform at inert primes with a unit shared sum

In the [inert discrepancy model](euler-pollock-exact-inert-density-peak-tail.md), fix an odd inert prime p and a unit shared sum h. At every precision k≥1, the discrepancy distribution is exactly

    (1−p^−2)/p

from uniform in total variation. The entire difference is detected by the single question “is v divisible by p?” No higher digit improves that test.

For v a unit, only unit centers contribute. The maximal norm density 1+1/p bounds the full row density by (1−1/p)(1+1/p)=C<1. Conversely every bin with p|v has density greater than one. For k=1 this is immediate from the exact peak 1+C. For k≥2, the unit centers contribute exactly C because the quadratic F=19a²−8ha+h² has no zero mod p for unit h at an inert prime. Centers of valuation one give at least (p−2)(1+1/p)/p: if v≡0 mod p² the forced norm is a unit for every unit part of a/p, while if v has valuation one, only one of the p−1 unit parts mod p can make h²+v/a vanish. The scaling by a cancels the stratum size exactly as in the inert density proof. Consequently the total density on every nonunit bin is at least (2p−3)(1+1/p)/p>1 for p≥5.

It follows that TV is the mass surplus of the nonunit class. The probability V≡0 mod p is 1/p from zero center, plus (1−1/p)(p+1)/p² from unit centers, since their forced norms are nonzero mod p. Subtract the uniform mass 1/p to get C/p. This matches the binary distinction between named fine density and the optimal coarse observer: many layers produce peaks, but total variation against uniform needs only one residue bit.
