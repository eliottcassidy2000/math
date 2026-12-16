# Penultimate sign: exactly 2d−4 four-source repairs

Let P=2^d, d≥3, and place the one negative sign at (P−2,0), with depth counted upward from the sources. Use the [invisible-edit quotient](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md), and the [positive adjacent-swap rule](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md). Then:

* The two-source menu alone has rank P−2d, and preserves parity separately at each (index parity, Hamming weight).
* The full rank is P−4, preserving only total parity separately on even and odd interior indices.
* Exactly 2d−4 extra gate masks are needed on top of the complete two-source menu, and all can be chosen to have exactly four sources.

## Proof

For a gate (u,i), set n=P−1−u. Invisibility is i & u ≠ 0; the negative mark flips activation precisely when i is a submask of n−1 (if the negative gate is strictly downstream). For u even, n is odd, so every submask of n−1 is already a submask of n, and no invisible gate changes activation. All gates u=2^j with j≥1 keep the adjacent swaps at bit positions j,j+1, connecting exactly the binary words with fixed low bit and fixed Hamming weight. For u=1, the invisible i are odd, the single carry occurs exactly at i≡1 mod 4, and these are exactly the i for which activation flips. Thus every u=1 response vanishes. These exhaust the possible two-source responses. There are 2(d−1) nonempty blocks on P−2 interior sites, giving rank P−2d.

Every remaining response stays globally even on each index parity: an even u puts the entire even-weight mask in one parity, while an odd u with at least two one-bits puts exactly half of its at least four sources in each parity. Thus we can never exceed P−4.

Use u=3, so n=P−4. For odd i, the mark flips activation and the unsigned carry count is two, so all these gates are active. For 0≤t<2^(d−3), the index i=1+8t gives a four-source row whose even sites have equal Hamming weight, and whose odd sites join consecutive weights 1+wt(t), 2+wt(t). At i=3+8t the roles reverse: the odd sites have equal Hamming weight, and the even sites join the same two weights. In the quotient by the two-source menu, each such row is therefore an individual edge in one of two paths on the weights 1,…,d−1. Choosing one t at each weight 0,…,d−3 gives two full paths, of combined rank 2d−4. This meets the rank lower bound on extra gates.

This is a static rank/completion result, not an adaptive or one-lie read bound. The graph built from adjacent swaps (two-source masks) is disconnected into Hamming slices, but the four-source menu connects them on each parity side. The two remaining parity components really cannot connect in this reference. The model does not assert any actual prime block.
