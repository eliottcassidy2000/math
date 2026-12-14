# Nonstationary fold differences have an exact local-entropy clock

**PROVED for the constructed sampling measures.** Extend [Shannon's stationary one-bit entropy comparison](https://github.com/eliottcassidy2000/math/commit/738421ca11b5114fd06ae419eeda6a75bf1e8903) and [Euler's uniform dimension gap](https://github.com/eliottcassidy2000/abstract-structures/commit/ed96980825f4e722ddf0c0904d2ff951381b3084). Their mixed support may be an interval, but its difference measure need not even be exact-dimensional.

Choose any deterministic itinerary of the digit sets A={0,2,3,4,5,7}, B={0,2,5,7}, C={0,7}. Let Y=Σ_i 8^(−i)D_i, where D_i is the difference of two independent uniform picks from the indicated set, independently across i. Write Q_n=floor(8^n Y). For ν the law of Y, almost surely the lower and upper local dimensions of ν are respectively
```
liminf H(Q_n)/(n log 8),    limsup H(Q_n)/(n log 8).
```
Here local dimension means the liminf or limsup of log ν(B(Y,r))/log r as r goes to zero. In fact the pointwise normalized surprise of Q_n differs from its normalized expectation by o(1). No stationarity or order-frequency assumption is imposed.

## Two-way carry budget and concentration

Fix a block length b, first take n=mb, and let Z_j be the raw signed sum within block j, reduced modulo 8^b. The m variables Z_j are independent. Given all raw future digits, the carry into any block is −1 or 0, since the normalized tail lies in [−1,1] (the endpoint +1 has probability zero). Thus the observed base-eight block is Z_j plus one of these two carries modulo 8^b. Conversely, the observed block gives at most two possibilities for Z_j. The integer part of Y contributes at most one extra sign bit. Consequently Q_n conditioned on Z=(Z_j) has at most 2^(m+1) possibilities, and Z conditioned on Q_n has at most 2^m possibilities. In particular |H(Q_n)−Σ_j H(Z_j)|≤(m+1)log 2.

Let I(W)=−log P(W) evaluated at the sample, and use the analogous conditional notation. For a conditional law supported on at most M values,
```
P(I(W|V) > log M + t) ≤ exp(−t),
```
by summing the probabilities of at most M small atoms for each V. Apply this in both directions, use Borel–Cantelli with t=εn, and use I(Q_n)−I(Z)=I(Q_n|Z)−I(Z|Q_n). The resulting almost-sure limsup of |I(Q_n)−Σ_j I(Z_j)|/n is at most (log 2)/b. For fixed b the independent block surprises are uniformly bounded by 2b log 6, since any represented block has at least one input-pair spelling. The strong law for independent bounded variables therefore makes Σ_j(I(Z_j)−H(Z_j))/n tend to zero. Thus the limsup of |I(Q_n)−H(Q_n)|/n is at most 2(log 2)/b on these multiples of b. For intermediate n, use nesting and monotonicity of both surprise and expected entropy; the entropy increase across the intervening levels is at most b log 8. Intersect the probability-one events over b and let b tend to infinity.

To pass from cells to balls, at radius 8^(−n) the ball contains the sample's whole cell up to null endpoints and meets at most the two neighbors. The probability that either neighbor has mass greater than exp(εn) times the sample-cell mass is at most 2 exp(−εn): sum the small-cell masses against the corresponding neighbor masses. This is summable. Cell and ball log masses differ by o(n) almost surely; monotonicity treats radii between grid scales. Nonatomicity holds already for the independent source with at least two distinct separated digits at every step, and is preserved by convolution with its reflection.

## Same support, two distinct local dimensions almost surely

Use only A and B and alternate pure stages, with each new stage length more than the square of the length already written. Both orders give the [same interval difference support, including their mixtures](https://github.com/eliottcassidy2000/math/commit/4c8dd671a6ac5d91aa3e0a0a7f22c86db16bfb1e). Denote the stationary entropy rates of A and B by h_A and h_B, with h_A>h_B by Shannon's separated brackets.

At the end of a pure stage the normalized entropy tends to that stage's stationary rate: split into the whole earlier prefix and the final stage and lose at most three bits of carry entropy, while the earlier prefix has negligible length. At all intermediate depths partition into fixed b-blocks. Only o(n) digits in boundary-crossing blocks are discarded when b is fixed. The remaining blocks are pure; their normalized entropy rates are within (log 2)/b of h_A or h_B by the stationary comparison. Letting b grow pins the liminf and limsup to h_B and h_A respectively. Hence almost every point has two *different* local dimensions on one and the same interval support. The order of stages distinguishes measures, not just abstract support dimensions or their packing gauges.

No prime-gap randomness or occurrence is inferred.
