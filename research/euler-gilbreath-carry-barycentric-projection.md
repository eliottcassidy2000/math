# The carry fractal has three identical singular barycentric projections

Take the tilted spatial measure in [Gauss's carry-budget theorem](https://github.com/eliottcassidy2000/math/blob/cfd7b199ddde9e83f72ea62b818c5a15ee5e12b8/research/gauss-gilbreath-carry-budget-spatial-fractal-law.md), at carry fraction 0<a<1/2, with plotted coordinates X,Y. Then **X, Y, and 1−X−Y have the same law**, and each is singular. Almost surely the binary ones frequency in all three is exactly (1+a)/3. In particular each projection is supported on a set of Hausdorff dimension at most H₂((1+a)/3)<1, where H₂ is binary entropy. This does not assert equality in the dimension bound.

## A three-leg symmetry before taking limits

Put N=2^k−1. On the full Pascal triangle i+j≤N let the third integer coordinate be l=N−i−j. Then the exact valuation of the Pascal entry is

    v₂ binom(i+j,i) = s₂(i)+s₂(j)+s₂(l)−k,

where s₂ denotes the binary digit sum. Factorial valuations give s₂(i)+s₂(j)−s₂(i+j), and l is the k-bit complement of i+j. Thus the actual finite truncation, every exact carry layer, and every bit-width mark imposed only by the valuation are invariant under permuting i,j,l. The register used in the limiting theorem removes the specified boundary diagonal, but this has vanishing relative mass at fixed a>0 by the same coefficient estimate there. Passing to the limit gives exchangeability of (X,Y,1−X−Y), not just equality of its three marginal means. At finite k their total number of ones is exactly k plus the carry count.

## The common marginal is not Lebesgue

Along the two-state reversed carry law the mean forward carry per step is a almost surely. For each reversed step, write b for its old state, h for its new state, and u,v for the emitted bits. The corresponding bit of the complemented sum is w=1−(u+v+h−2b), so

    u+v+w = 1 + 2b−h.

This w is the binary bit of 1−X−Y: this follows by summing the identity with place weights 2^(-d) and telescoping, with initial b=0, or by the finite-prefix carries. Ambiguous dyadic expansions have probability zero under the tilted law. The three bit sequences have the same frequency almost surely by the ergodic theorem for the labeled reverse chain and exchangeability (alternatively the three symbol matrices agree by inspection). Their sum has frequency 1+a by the identity, so the common frequency is (1+a)/3. Lebesgue binary expansions instead have frequency 1/2 almost surely. Counting words in frequency bands by binomial coefficients gives the stated entropy dimension upper bound.

A further exact readout is that for any coordinate its hidden Markov symbol matrices in forward orientation are

    M_0=[[2,0],[1,z]],    M_1=[[1,z],[0,2z]],

where z is the carry tilt and M_0+M_1=T(z). For the displayed reversed spatial law use the reversed, Perron-normalized transitions. The matrices for w agree with those for u because u+v+h−2b is the sum bit, not the complemented bit. The uniform-weight limit z=1 allows unbiased marginal frequency; there is no such flattening for any fixed a<1/2. This describes where the precision register reads, not prime adjacency or the first Gilbreath column.
