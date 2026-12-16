# A universal lower bound on the Mondrian square side, sharp for shape capacity

The [all-count construction](https://github.com/eliottcassidy2000/each-problem/blob/4287613e5b11dd9df552a04c4d91ecf0b2337778/mondrian/perfect-squares-every-count-from-42.md) and the [strip-ladder side estimate](https://github.com/eliottcassidy2000/math/blob/7bff76e22f904f9f4821df491ee2c2721367ab30/research/ramanujan-mondrian-two-frame-grid-exact-exponential-growth.md) give a constructive integer side with log N=O(k). A different question is how small **any** perfect integer square of k tiles can be. Uniformly over all layouts,
[
  \log N \ge (1/\log 3-o(1))\log k\log\log k .
]
In particular no polynomial side bound in k is possible, regardless of how the seams are chosen. The constant is sharp for the relaxed requirement of having k pairwise noncongruent equal-area integer rectangle shapes that each fit separately in the square and whose areas sum to N². It is not known from this argument to be sharp for actual tilings.

## Lower bound: the square forces almost-even exponents

Let T=N²/k be the common tile area. Each unordered integer dimension pair uses a divisor pair of T, so k≤(τ(T)+1)/2. Let s be the squarefree kernel of k (keep precisely the prime factors with odd valuation). Since kT is a square, T=s u² for an integer u. Consequently
[
 \tau(T) \le 2^{\omega(s)}\tau(u^2)=k^{o(1)}\tau(u^2).
]
Here ω(s)=O(log k/log log k): the product of that many distinct primes is at least the factorial of their count plus one. This square constraint is why the ordinary maximal-order bound for τ(T) loses a constant.

For completeness, the required upper estimate on square divisor counts follows by a direct split. For fixed η∈(0,1), let y=(log u)^(1−η) and write u=∏p^{a_p}. Small primes p≤y contribute at most O(y log log u)=o(log u/log log u) to log τ(u²), since each term is log(2a_p+1)=O(log log u). For larger primes, 2a+1≤3^a, and
[
 \sum_{p>y} a_p\le \frac{\log u}{(1-\eta)\log\log u}.
]
Letting η tend to zero gives log τ(u²)≤(log 3+o(1))log u/log log u. Invert this bound using log τ(u²)≥(1−o(1))log k. Finally N=u√(ks)≥u, proving the stated bound. The entire deduction uses shape noncongruence and the square area identity, not whether a layout has guillotine cuts.

## Matching upper scale for shapes that fit separately

Let j=ceil(log(5k)/log 3) and M be the product of the first j distinct primes. Put N=kM and T=kM². Select candidate heights among the divisors h of M² in [M,kM]. Their other side T/h is also at most N, and h≤N, so each shape fits in the square. A uniformly selected divisor h of M² has independent exponents 0,1,2 with equal probabilities. Hence log(h/M) is symmetric and has standard deviation O(√j log j), since the j-th prime is O(j log j) by the prime number theorem. The window [0,log k] therefore contains at least 1/2−o(1) of the logarithms. Because 3^j≥5k, this gives more than 2k candidate oriented heights for all sufficiently large k. Passing to unordered pairs identifies at most two candidates per shape. Choose any k remaining shapes. They have total area kT=N², but that area equality and individual fit do not give a packing.

The prime number theorem also gives
[
 \log N=\log k+(1+o(1))j\log j
       =(1/\log 3+o(1))\log k\log\log k.
]
Thus the lower scale is exact already for the square-constrained divisor-pair problem. A stronger lower bound for actual perfect tilings must use geometry, not just the number and size of integer factor pairs.

The [42-piece divisor-port classification](https://github.com/eliottcassidy2000/math/blob/dcb90cee8da7c36e17fccc8f46bbf76435a4ccd1/research/mondrian-42-profile-all-integral-rectangle-areas-without-factoring.md) supplies the rectangle/square distinction. [The two-axis grid budget](https://github.com/eliottcassidy2000/math/blob/3d63bb2f0aef0117b3c9e6ddfba93041ba816ffb/research/heraclitus_mondrian_module_grid_type_and_joint_factorial_budget.md) motivates retaining parity of the prime exponents instead of counting arbitrary areas. The [one-axis planar-flow atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/planar-flow-replaces-second-mondrian-seam-register.md) identifies the missing geometric condition after shape selection: compatibility in one common seam graph. This is a side-length bound, not a P-vs-NP result.
