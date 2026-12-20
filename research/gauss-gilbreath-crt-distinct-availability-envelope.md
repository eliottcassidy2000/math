# The capped common-tail envelope with distinct available slots

[Hadamard's capped envelope](https://github.com/eliottcassidy2000/math/blob/c6865bf2aec0c711ea9b46b406d97497c6bc8c8f/research/hadamard-gilbreath-crt-sharp-capped-tail-envelope.md) uses one common weight cap h. An archived prime list can instead supply decreasing *individual* caps h₁≥h₂≥…>0, each <1/4. For an actual tail, the sorted marks satisfy xᵢ≤hᵢ when hᵢ are the sorted available prime weights. In the real relaxation allowing each such slot to be partially filled, the sharp lower envelope remains piecewise linear with rational corners. It retains the distinct prime inventory, not just its largest weight.

Put rᵢ=(1−2hᵢ)/(1−hᵢ), sᵢ=3rᵢ−2 and let Aₖ=∏_{i≤k}rᵢ, Bₖ=∏_{i≤k}sᵢ, both initially 1. For Aₖ₊₁≤R≤Aₖ, the sharp bounds are

    Bₖ(3R/Aₖ−2) ≤ H ≤ R³.

Here R and H are the common-tail product ratios already used in the capped test. For the exact list of all available shifted primes, Aₖ→0 by divergence of the prime reciprocal sum; arbitrary positive R are covered. The upper edge R³ is sharp if the cap inventory is infinite with divergent sum. With a finite list, retain the cubic as a bound, not necessarily sharp.

## Proof

Let yᵢ=−log[(1−2xᵢ)/(1−xᵢ)] and f(y)=log(3e^(−y)−2). The caps become a decreasing list of nonnegative upper bounds uᵢ=−log rᵢ. For fixed Y=−log R the packed vector (u₁,…,uₖ,Y−Σ_{i≤k}uᵢ,0,…) majorizes every feasible vector: the sum of any j coordinates cannot exceed Σ_{i≤j}uᵢ, or Y. Strict concavity of f proves the lower bound and gives equality at that packed vector. Apply finite majorization to a partial list and pass to the limit for infinite tails. The cubic upper bound is f(y)≤−3y; when the cap inventory diverges, even after clipping each cap to ε the capacity stays infinite, so total Y can be filled with pieces of size at most ε. This makes the cubic sharp in the limit.

The lower slopes are 3Bₖ/Aₖ, increasing in R since sᵢ/rᵢ<1. Thus Hadamard's rational comparison still needs endpoints and at most one slope-crossing corner for c≥0 in a+bR+cH. For c<0 use the cubic and the two endpoints. An already audited finite list can also be followed by a constant bound on all subsequent slots; this leaves an exact envelope for the enlarged hybrid relaxation, with no extra prime search. For example, retaining only the first two available weights h₁>h₂ and setting all later caps to h₂ strictly improves the uniform h₁ envelope whenever R<r₁. The initial cap compacts all availability to one number; the varying-cap version keeps just the slots that change the product-floor bound.

These are common-tail branch tests. They do not claim that a fractional minimizing slot is a prime or decide arbitrary branch ties.
