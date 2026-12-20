# A surviving cap value certifies its entire original cone

Let a row take values in the real interval [0,M], M>0, and update by adjacent absolute differences. Then the depth-t cell at site i equals M **if and only if**
1. every original site i through i+t belongs to {0,M}, and
2. the XOR of the marked M bits at odd binomial coefficients in row t is one.

Thus in the cooled cap-two model, a single odd site *anywhere* in a seed lightcone excludes height 2 at its apex, not just when the whole parity row vanishes. On an N-site ring with any initial 1, height 2 is gone everywhere by tick N−1. This sharpens [Gauss's parity-extinction lemma](https://github.com/eliottcassidy2000/math/blob/f781d731da23bfcda4aa3d020600940f7e75ed7f/research/gauss-gilbreath-cap-two-periodic-exact-extinction.md) in the case parity never vanishes: the board still becomes binary, though it need not become zero.

## Reverse a saturated path

If the apex equals M, one parent equals M and the other equals 0; the full array stays in [0,M]. Inductively the full depth-(t−1) cone of the M-parent consists only of extremes. The other parent's cone overlaps it in all but one extreme boundary site. Hold those overlapping original sites fixed. As the remaining boundary value is propagated down the exterior diagonal, its intermediate neighbors arise solely from the known extreme slots and therefore are always 0 or M. The unknown is transformed at each step by x↦x or x↦M−x, since it stays in [0,M]. The output at the other parent is 0; thus the missing original value must itself be an extreme. This proves necessity by induction, with t=0 immediate. Sufficiency and the exact XOR condition follow because after dividing by M the entire cone now evolves by binary adjacent XOR. Lucas's rule selects its odd binomial coefficients.

At M=2 over integers, condition 1 excludes any 1 anywhere in the cone. More explicitly the height-two bit at depth t is
```
1{all original parities in the length-(t+1) window are zero}
  × XOR of initial height-two bits at the Lucas support of row t.
```
The formula is not a parity-only test; the XOR on the surviving windows can still cancel. For each N≥2 the deadline N−1 with at least one 1 is sharp: use one 1, one 2 at an endpoint of the other length-(N−1) interval, and zeros elsewhere. That interval's depth-(N−2) apex is 2. No primeness or actual periodic prime gaps are presumed.

## Apply after cap-six cooling

[The cap-six cutoff through 19](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) makes the half-gap board ternary by depth 51 under its hypotheses. It stays ternary, so optionally advance to depth 64. Let p_i be the initial half-gap parity. At depth 64 the parity is p_i XOR p_(i+64). Therefore any surviving height 2 at depth 64+t forces p_j=p_(j+64) at **every** position j from i to i+t. This is literal local 64-periodicity across the entire raw parity cone. It leaves only one cap-two Lucas cancellation to test inside such a cone. This is a necessary condition on the bounded-gap windows, not a theorem excluding all long periodic parity windows or proving Gilbreath's leading wall.

Archive parallels: [rooted observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) uses one named local read instead of a global total; [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) suggest retaining the entire dependency cone before the boundary; [guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) give a different separation between an allowed support and a bit read on that support.
