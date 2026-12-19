# Capping the current append saves exactly one pulse in shield propagation

[Littlewood's full-range theorem](https://github.com/eliottcassidy2000/math/blob/5f0e1bf5fcc40434d029703ac69ae0a00b03ce18/research/littlewood-gilbreath-uniform-complete-shield-propagation.md) requires 2H−2 pulses to pass the complete cold interval through an append that may be much larger than the old cap H. If the current half-gap is also capped at H, the exact threshold is instead **2H−3** for H≥3. At one fewer pulse there is a complete old edge and a capped cold append that leaves a *positive* hole. Moreover increasing the cap on the current append from H to H+1 loses the one-pulse saving: 2H−2 is already sharp for that wider range.

## Short proof

Write D for the start of the binary suffix and W for its number of ones. With old heights and current append in [0,H], every new height is in [0,H], in particular the entering height L at D. Processing the W ones lowers L to zero and thereafter toggles; zeros repeat a height unchanged. With W≥2H−3≥H−1 the last height is binary. Since consecutive heights in this suffix differ by at most one, the backward interval test accepts the whole new suffix. Its resulting budget is at least
```
1 + floor((W+1)/2).
```
Indeed, on deleting repeated visits caused by old zeros, for L≤W the sum is L(L+1)/2+ceil((W−L)/2), minimized at L=0 or L=1; if L=W+1 it is bigger. The bound at W=2H−3 is H. Each earlier new height is at most H, so all earlier heights are accepted as well. The old edge itself is complete since its suffix already builds budget 1+W≥H.

For sharpness at cap H take the old edge (0,H,1,…,1) with W=2H−4 ones. Its old shield passes for H≥3. Appending h=H gives new heights (H,H,0,1,0,…,0). The suffix budget is H−1, so the second H fails the backwards test. The first H shifts the largest bad half-gap to exactly H by the [largest-hole formula](https://github.com/eliottcassidy2000/math/blob/d5519c289d5fcb6976f58e8c3e368b0574e7ff94/research/erdos-gilbreath-anchored-right-edge-complete-interval-and-shortest-hole.md).

For the slightly wider range h≤H+1 use the same old shape with W=2H−3, and append h=H+1. The new heights (H+1,H+1,1,0,1,…,0) end cold, but the binary suffix gives budget only H. The largest hole is exactly H+1. Thus the difference between the caps H and H+1 is not an artifact of a zero-only hole. All examples are integer edges, not claims about which edges occur on consecutive primes.

[Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) here is the difference between lowering the entering height and passing the entire next shield. The [joint probe](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is the same new suffix providing both a cold apex and enough budget for the cap. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) matters in the sharp examples: a leading zero leaves the old folds unchanged at that step, but adds a new height at an actual address, turning a zero-only hole into a positive one. This does not prove renewal of the reserve or an upper bound on real prime gaps.
