# Exact free-phase deficit and an actual lower bound on lonely shifts

The [dyadic two-coset classification](https://github.com/eliottcassidy2000/math/blob/11b8b8b04a96891b27d6704f8c5d95dc124633e2/research/heraclitus-lonely-runner-dyadic-two-coset-exact-cover-test.md) can count missing shifts, not just rule out a cover. Keep its profile: N=2^h shifts, q=2^e odd speeds, and two nonunit speeds at each valuation e,…,h−2; the modulus of a size-q coset is d=N/q≥4. For the q unoriented inverse types, let k be the largest multiplicity of an unoriented class modulo d. Define D by

    D = q−k    if k<q;
    D = 1      if k=q and the oriented sum fails;
    D = 0      otherwise.

Then at least D actual shifts meet the Lonely Runner threshold at each safe anchor time. The free-phase packing model attains this deficit exactly. In particular, the number of guaranteed shifts need not be limited to one.

## Lower bound including unsaturated phases

Every nonunit bad set has cardinal divisible by q and is a union of full size-q cosets. If their union is smaller than its nominal capacity N−2q (because of an overlap or a missing class), its deficit is at least q. Even all q odd edges cannot restore those q missing shifts. Otherwise the residual set is two full size-q cosets.

If the two cosets have the same parity, each odd edge hits at most one residual shift, giving deficit at least q. If they have opposite parity, an edge can hit both only when its type modulo d agrees with that fixed coset difference up to sign. At most k edges can do so, so the residual coverage is at most 2k+(q−k)=q+k. When all q types align but the forced orientation sum fails, the exact classification instead forbids covering the final slot, proving D=1.

## Attaining the bound in the free-phase model

Choose the two opposite-parity residual cosets to agree with an unoriented class attaining k, and fill the complement with the binary-tree nonunit cosets as in the classification. If k<q, orient the aligned labels. Extend their displacement list to q components of zero sum, using q−k dummy labels of which at most one has to be nonzero. [Hall's prescribed-differences theorem](https://doi.org/10.1090/S0002-9939-1952-0050579-7) gives a perfect matching of the two cosets. Keep only the k actual matched edges. For each discarded dummy, use one unaligned type to hit a different unmatched site on the first shore; its other endpoint falls outside the residual cosets, and overlap there is harmless. This realizes coverage q+k. If k=q and the sum fails, change one displacement to a dummy that makes the sum zero. Keep the q−1 actual edges; place the remaining actual edge at the one missing site on the first shore. Since the new label is not the dummy, it cannot hit the other missing site, so the coverage is exactly 2q−1. The exact-cover case is Hall's theorem itself.

For example types {1,3,5,7} pass the old free signed sum 1+7=3+5. At N=32,q=4, their two different classes occur twice each mod 8, so at least two of the 32 actual shifts are lonely for this profile. At N=64,q=4 the four types belong to four distinct classes mod 16, so at least three of the 64 shifts are lonely. Actual speeds in both examples are obtained by inverting the four types modulo N, using two speeds at each required valuation, and adding the consecutive anchor multiples of N as before. The larger guarantees use exact coset geometry, not a count of independent bad endpoints.

This is a finite-packing result for the specified profile. It does not reach every sixteen-runner speed set or clear the unrestricted conjecture.
