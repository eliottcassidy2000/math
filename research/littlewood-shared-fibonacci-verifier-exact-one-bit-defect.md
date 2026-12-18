# The two-seed Fibonacci verifier has an exact one-bit defect

For the [shared Fibonacci chain](https://github.com/eliottcassidy2000/math/blob/19b9beab5de8ef6c88e966aa31f4969333c0a51d/research/littlewood-shared-fibonacci-verifier-two-generator-transient.md) with P=n+1 probes, the full cost is

    B(k) = 2k + 1_{k not in <F_(n−2), F_(n−1)>}.

Thus the sparse two-seed construction has the same one-bit defect property as the [two-copy DAG and join](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md). It needs neither a separate fallback block nor an extra probe address.

The exact-cost criterion is already known. For the upper bound let the odd chamber weigh k+1 and the even chamber weigh k, including the balancing probe. Every exchange then passes iff the odd subset weight minus the even subset weight lies in {0,1}: the replaced even baseline has weight k, and the complemented support must also retain k. For a chain probe, the permitted perturbation of the opposite-sum recurrence is consequently 0 or +1 in the odd chamber and 0 or −1 in the even one.

First consider 0≤k<F_(n−1). Set the first two probe weights to zero and set u_3=1; this is a legal odd perturbation. Keep adjusted chamber totals A'=A−1, B'=B after this step, both initially zero. Each subsequent probe i updates its adjusted chamber by adding the opposite adjusted chamber total and a free bit b_i. Indeed its actual weight is B'+b_i for odd i and A'+b_i for even i; relative to the actual opposite chamber totals the perturbations are b_i and b_i−1, respectively. All weights stay nonnegative.

The latest adjusted chamber is always at least the other, since its update adds two nonnegative totals and a bit. At probe n its value is

    Σ_(i=4)^n F_(n−i+1) b_i.

This follows by propagating one unit through successive alternating updates. The available coefficients are F_1,…,F_(n−3), including the initial two ones when there are at least two terms. Their subset sums fill [0,F_(n−1)−1]: start with an empty interval, and every next coefficient is at most one plus the sum of the previous ones. Choose bits giving k. The chamber of the last probe therefore has adjusted total k, and the balancing probe fills the opposite adjusted chamber up to k. This gives the required actual totals k+1 and k, so the complemented bank is covered.

For any k, divide by F_(n−1) and add an exact cover for that multiple (using just the second starting weight) to the construction for the remainder. The cost is at most 2k+1. At a gap it cannot be 2k, and at a monoid level the old exact construction applies. The recurrence and totals were replayed for 56,000 pairs with 5≤n≤18 and 0≤k<4000. These are repeatable-probe verifiers, not fixed Rule 30 offsets.
