# Two Frobenius-weighted readings locate one switch and detect two

The [fixed switch sketch](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md) detects any single binary two-by-two switch before its erased packet labels are known. A pair of readings with stronger tags handles **two distinct switches**, including overlapping rectangles. The statements are about the pooled linear measurement, not about two Moore completions.

On each shore the 90 named five-anchor packets are size-five sets on 45 anchors and any two share at most one anchor. Exactly ten packets contain each anchor. Assign field weights to anchors, with packet tag equal to the sum of its weights. Work in the binary field of size 2^22. It is possible to choose weights so that all 4,005 sums of **unordered pairs of distinct packet tags** on that shore are different.

## Why the stronger tags exist

Each packet-pair sum represents the binary incidence of the symmetric difference of two five-sets. All 4,005 incidence vectors are distinct. If two pairs share a packet, equality would identify the other packets. If disjoint, equality would make the XOR of four distinct five-sets zero, but an anchor of the first set lies outside the other three because each intersection has size at most one.

Assign anchor weights one by one. Consider each required inequality between two pair sums at the last coordinate where their incidence vectors differ. Each such constraint forbids only one weight. At an anchor, exactly (10·80=800) pair-sum vectors contain that coordinate and (4005−800=3205) do not. Thus there are at most (800·3205=2,564,000) forbidden values at any step, strictly fewer than (2^{22}). Greedy assignment works. In particular each pair sum is nonzero: otherwise the two individual tags coincide, and pairing them with a third tag violates pair-sum injectivity.

## Two readings

Let (alpha_i) and (eta_j) be the fixed anchor weights, (E_{ij}) the pooled grid, and use
```
S_0 = sum_(i,j) α_i β_j E_ij,   S_1 = sum_(i,j) α_i² β_j E_ij.
```
A switch on two packet labels per shore changes these by ((AB,A²B)), with A and B the corresponding nonzero sums of packet tags. The second identity uses the Frobenius map: squaring commutes with the anchor sum in characteristic two. Their quotient is A, and dividing the first by A then gives B. Both unordered packet pairs are therefore recovered from the two changes. A zero/nonzero test also works for any sum of two distinct switches: if their two sketches canceled, the two sketches would be identical, which would force both unordered packet pairs to agree. This argument does not assume the rectangles are disjoint. It does not assert detection of arbitrary combinations of three or more switches.

The price is two 22-bit field values for both guarantees, rather than the smaller existing budget for merely detecting one switch. The field size here is sufficient, not claimed sharp. The construction parallels the packet/wall distinction in multitime Gilbreath: keep a second structured read to distinguish cancellations that a scalar projection permits.
