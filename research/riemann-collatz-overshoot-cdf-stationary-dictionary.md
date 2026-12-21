# The Collatz jump-layer overshoot is a truncated stationary readout

The overshoot CDF in the [moving-phase boundary layer](riemann-collatz-second-order-jump-boundary-layer.md) does not need a separate stationary calculation. For a phase u∈[1/4,1/2) and 0≤c≤3/2 it is exactly
```
Pr(C≤c) = F((2c/3)u) / F(u).
```
Thus the *first-order* stationary CDF determines the smoothing shape of every *second-order* jump. The individual reset words still determine that jump's magnitudes and horizontal scales.

## Proof

Use the fair stationary affine chain and any small wall b<1/2. At a time just before an odd bit, the state has the unconditioned stationary law F, since the next bit is independent of the past. Condition this state to be at or below b. In the preceding odd block this is exactly the condition that its run of even bits has reached the kill threshold k_b(X), where X is the post-odd height. Given X, that condition has probability 2^(−k_b(X)), and the excess number of even bits has the independent geometric law Pr(D=d)=2^(−d−1). Therefore the conditional pre-odd state is distributed as X 2^(−k_b(X)−D) with X biased by that threshold probability.

The following odd landing is 1/2 plus 3/2 times the conditional state. Consequently its excess height divided by b has CDF F((2c/3)b)/F(b). With b=2^(−m)u, the exact dyadic scaling F(v/2)=F(v)/2 for 0≤v<1 eliminates m, giving the stated identity and the same C used in the moving-phase calculation.

An equivalent check is to start at an entrance, where the entry height divided by b lies in (1/2,1] with CDF 2F(tb)/F(b)−1 on that interval, and then let the independent geometric age run until the next odd bit. The mixture telescopes by the dyadic scaling. Both readings are stationary and continuous-model only.
