# Synchronization through a growing prime wheel forces unbounded mean quotient cost

The [exact semicircle transport theorem](https://github.com/eliottcassidy2000/math/blob/a2fafe393a18f65f6b1b451a204036b5dfe7f2e5/research/ramanujan_gilbreath_wheel_directed_transport_prime_class_tariff.md) gives the mean cost per gap on an odd synchronized wheel W under uniform prime-label frequencies. Its formula is
```
c(W) = (W+1)/2 − W m(W)/φ(W),
```
where m(W) is the smallest unit count in a cyclic interval of (W+1)/2 slots. The exact formula matters here, not just the previously tabulated constants.

If 15 divides W, projection of a uniform unit-mass walk on W to the wheel 15 keeps the gap quotients t and sends uniform measure on units to uniform measure. Synchronization H≡−2 is preserved. Thus the optimal cost c(W) is at least c(15)=19/8. In the formula for c(W), m(W) is an integer and φ(W) is even. The lower bound c(W)>1/2 therefore forces
```
m(W) ≤ φ(W)/2 − 1,          c(W) ≥ 1/2 + W/φ(W).
```
As W goes through odd primorials, W/φ(W) tends to infinity by Euler's product. So the prime-class-uniform limiting tariff on deeply synchronized wheels grows unboundedly; it is not merely the constant obtained from any particular finite wheel.

## Actual consequence and quantifier order

Consider a sequence of actual consecutive-prime blocks of lengths tending to infinity, with half-gaps 1+H_j t for nonnegative integer t and plateau height H_j. Suppose that for each fixed odd prime p eventually p divides H_j+2, and for each fixed wheel W the empirical starting-prime residues tend to the uniform unit distribution. Then the block mean of t tends to infinity. For any fixed target B, first choose a fixed odd primorial W with 1/2+W/φ(W)>B. Eventually H_j is synchronized on this wheel. The finite cut inequality in the cited theorem now gives mean t>B for all sufficiently late blocks; the endpoint error is bounded by W and the weighted class-count error tends to zero with W fixed. Nothing assumes prime-class equidistribution for a wheel that grows with the input.

In particular no such family can have all its actual gaps bounded by a fixed multiple of H_j, or even bounded mean gap divided by H_j. This is a conditional statement about the highly synchronized branch with the specified actual prime distribution, not a universal cap, an exclusion for every H, or a proof that any such block exists. It complements the [single-gap matching law](https://github.com/eliottcassidy2000/math/blob/d57da86f31c53e91e329a700a3c4e4382c294be1/research/gilbreath-synchronized-wheel-individual-gap-coverage-charge.md), which makes sense before full frequency information is available.
