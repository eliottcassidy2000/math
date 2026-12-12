# Sharp one-bit fan growth with growing errors and erasures

The [sharp fixed-error law on all odd orders](https://github.com/eliottcassidy2000/math/commit/04f6e7a97f7f26cba3a48aa9e394330e7785a0a7), also [obtained in parallel](https://github.com/eliottcassidy2000/math/blob/644cbaabe101c191841eb9a2385a7a0883abdf24/research/cyclic-fan-optimal-leading-count-all-odd-orders.md), has a uniform quantitative extension. Let n grow through odd orders, let e be the number of arbitrary wrong orientation bits and z the number of marked erased readings (old or cross), and put
```
b = 2e+z,   t = floor(sqrt(b/3)),   L=t ceil(log₂ n).
```
For b≥3 and b=o((log n)²), the optimal number of extra legal fans is **(1+o(1)) t log₂ n**, even when extra-to-extra reads are permitted. This includes growing budgets e→∞, where the prefactor is asymptotic to sqrt(2e/3) in the absence of erasures. If b≤2, the original bank's linear distance three already suffices.

More quantitatively, when b≥3 write D=ceil((b−2)/2)+2t. For the stated asymptotic range the lower and upper bounds are
```
t log₂ n − 2t log₂ t − t
         ≤ r_(e,z)(n) ≤ L + O(D log₂(2+L/D)).
```
Constants are absolute for sufficiently large n in the range. The same upper bound works with up to f whole extra fans erased (all cross reads for each such fan missing), replacing D by D+f, as long as D+f=o(L). The leading coefficient is still sharp for f=o(t log n). This is the single orientation digit, not the exact-valued setting.

## 1. Distance and the two combinatorial estimates

The decoding criterion for e errors and z erasures in a binary code is minimum distance ≥2e+z+1; the converse follows by placing z erasures and sharing the remaining differing reads across the two corruption patterns. In the [sunflower obstruction in the marked fan model](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663febb05), an XOR class of t-subsets cannot contain a three-sunflower: the equal-XOR petals hide a complete tripartite graph with at most 3t²≤b old edges and no new reads. That graph is Eulerian, so it is a difference of legal regular tournaments. The fiber bound 2^t t! gives 2^r≥binom(n,t)/(2^t t!), which is at least (n/t)^t/(2^t t!). This proves the displayed lower bound, also valid when whole-fan failures are additionally allowed.

For the upper bound, use the [short row-or-row-difference witness](https://github.com/eliottcassidy2000/math/commit/04f6e7a97f7f26cba3a48aa9e394330e7785a0a7) in any Eulerian difference graph with 1 through b edges, since b<3(t+1)². Either some nonzero row hits a nonempty even mask of size ≤2t, or two rows differ on such a mask. If that XOR activates d columns, each active column of the cross block contains at least two differing bits, by zero divergence. The old deck changes at least three bits as well. Thus d≥ceil((b−2)/2) gives total distance ≥b+1. Erasing f fan columns costs at most f in this particular row or row-difference mask.

## 2. A distance code with uniform, not fixed-budget, overhead

Start with the L bits of the t odd field powers over the enclosing field F_(2^ceil(log₂ n)). Vandermonde excludes zero XORs on nonempty even masks of size ≤2t, including when t grows. Append m random binary parity forms to the systematic coordinates, where
```
m = O(D log₂(2+L/D)).
```
To justify the bound when D=o(L), there are at most exp(O(D log(2+L/D))) nonzero systematic vectors of weight <D. For each, the appended weight is Binomial(m,1/2). If m is a large constant times D log(2+L/D), a Chernoff bound makes the probability of weight <D at most exp(−c m); the union bound gives a choice of forms avoiding every failure. Zero forms can simply be omitted. The raw code then has distance ≥D. For whole-fan failures use D+f in this argument. Since t=O(sqrt b)=o(log n), D/L=O(t/log n)=o(1); and x log(2+1/x)→0 as x→0 shows that m=o(L).

## 3. The window repair survives growing t and the longer bank

The [odd-polynomial trace and local repair proof](https://github.com/eliottcassidy2000/math/commit/04f6e7a97f7f26cba3a48aa9e394330e7785a0a7) used fixed t, but the numerical inequalities can be tracked. A nonzero coordinate is an odd-degree trace polynomial of degree at most 2t−1. Hasse–Weil bounds its imbalance on the full field by O(t sqrt n), still o(n^(2/3)) for t=o(log n). Uniform random injection therefore puts all O((log n)²) columns within O(n^(2/3)) of half by hypergeometric Chebyshev and a union bound; independence between columns is unnecessary. Conditional on an allowed weight each column is a uniform slice, giving parity bias O(n^(−1/3)) and physical-window weight variance O(n^(5/3)), as before. The second Chebyshev/union bound still makes every physical fan's imbalance O(n^(11/12)), because n^(−1/6)(log n)²→0.

The two-tap repair alters on the order of n^(11/12)(log n)²=o(n) fingerprint sites in total. Its linear reservoirs of 00 and 11 physical pairs persist, and the disjoint-use rule still changes at most one bit per fingerprint. Every tested even XOR of ≤2t terms thus loses at most 2t of its original weight. Whole-fan erasures remove at most f further active columns. This retains d as required in Section 1. In the lower bound the loss 2t log₂ t+t is o(t log n), completing the shared leading law.

The construction is probabilistic existence with a local legality repair. It does not determine the next additive term, the case b comparable to or above (log n)², or efficient optimal decoding at a growing budget.

## Distinct probes and a whole-fan lower bound

If probes must be distinct, choose distinct nonzero parity forms in the outer code: the probability of duplicate forms (including collision with any systematic form) is negligible in 2^L, so this is compatible with the distance argument. Apply the same Weil and hypergeometric estimate to every pairwise XOR of these coordinate forms as well as each individual form; there are only O((log n)^4) checks. Thus raw columns are separated from one another and from their complements by n/2+o(n) positions. The globally sparse repairs preserve this separation. The old frame's own coordinate vectors are singletons modulo constants, also far away. The physical transform is invertible modulo constants, so the added fans can all be physically distinct.

In the model with f entire added fans allowed to disappear, there is also the elementary lower bound r_(e,z,f)(n) ≥ r_(e,z,0)(n)+f whenever the no-loss count is positive: retain any r−f of the added fans and their surviving mutual comparisons; this must already be an admissible bank without whole-fan erasures.
