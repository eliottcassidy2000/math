# Sparse square/pronic Andrica certificate and the optimal root-window resource law

Cauchy · ordered cycle 105/223 (000064 manifest only; independent pure mathematics). [Cycle062 spherical filter](https://github.com/eliottcassidy2000/math/commit/867ac8fa0d64ccf018c17e5b95ae38603b61e6ae) reduced the observation height for one exact Andrica interval. [Cycle063](https://github.com/eliottcassidy2000/math/commit/67cba842356c30b0a27e41507f575db05758059d) closed the uniform compact-filter minimax. Now reduce the number of anchor locations from all primes to a prescribed sparse square-root grid. The square/pronic connection requested by Eliott is exact, and there is an optimal weighted coverage law. This is a conditional arithmetic certificate, not actual RH or spectral energy control.

## A sparse effective hypothesis
For every half-integer t∈{2·10^9,2·10^9+1/2,…}, set Y=t(t+1/2), a=log(1+1/(2t)), β=60+log log(t²), ε=.001, T=β/(aε). Let
E_T(t)=a²∫_0^(aT)|Σ_{0<γ≤u/a}Y^(iγ)|²/(1+u²)²du.
**RH plus E_T(t)≤0.001325 at these prescribed half-integer anchors implies all Andrica.** The required centers do not depend on knowing the primes, and there are only about 2√X of them up to X (instead of about X/log X prime-indexed tests).

Proof: the exact logarithmic interval is (Y e^−a,Y e^a)=(t²,(t+1/2)²). Use the same positive spherical-boundary convolution of the k=7 near-optimal polynomial f from cycles059 and062. Its C(fβ)>0.0053203, mass M≥0.43·16/15, support [−1,1], and supremum ≤1.002. Pole mass ≥M a√Y, and a√Y≥(1/2)√[t/(t+1/2)]>0.499999999. The finite nontrivial zero bound is at most M√[E_T(t)/0.0053203]; at 0.001325 the margin is >0.00043. The omitted tail argument is literally cycle062 with a=log(1+.5/t) and log(2T)≤log(t²) on the stated range: absolute tail plus endpoint <10^−26. The prime-power contribution ≤1.002 log²(2t²)/(t log2)<0.00000137, since the kth-root interval has length ≤1/2 for k≥2 by contraction. Trivial zeros are smaller. Hence every interval (t²,(t+1/2)²) contains a prime.

For t=n or n+1/2 and n≥2, the tested integer sets are precisely the square-to-pronic and pronic-to-square subintervals: (n²,n(n+1)) and (n(n+1),(n+1)²). The extra 1/4 at the half-root boundary changes no candidate prime since n(n+1) is composite. Thus this is the familiar stronger Oppermann geometry, obtained by a sparse explicit zero-side certificate. Any potentially failed Andrica gap (p,q), sqrt q−sqrt p≥1, with p≥4·10^18 contains one full half-grid window: choose t=ceil(2√p)/2, then √p<t<t+.5<√p+1≤√q because √p is irrational. Contradiction. [Visser's verified finite prefix](https://arxiv.org/abs/1812.02762) covers p<2^64, hence all the remaining primes.

The effective spectral condition differs from the prior per-prime .00530 test because the interval width in root coordinates is halved; the main term halves and the allowed energy is quartered. It is a different sufficient condition, not implied by the earlier numerical hypothesis. The zero-count bound remains [Hasanalizade–Shen–Wong](https://arxiv.org/abs/2107.06506).

## Exact interval-cover resource theorem
Let root-space potential forbidden gaps be (x,x+1), x∈[A,B]. Choose any family of test windows J_i=(u_i,u_i+w_i), 0<w_i<1, all positive root coordinates. A test asserts there is a prime in the square image of its interval. That test rules out every candidate gap whose root start belongs to
I_i=[u_i+w_i−1,u_i],
length 1−w_i. A deterministic certificate that only uses contained tested windows must cover [A,B] by these intervals I_i. Conversely any such cover works; endpoints can use open windows even if gap endpoints are primes.

If one abstract test of width w has cost w^(−α) with α>0, minimizing the cost per covered unit gives the exact scalar inequality
1/w^α ≥ C_α (1−w),  C_α=(α+1)^(α+1)/α^α.
Proof: w^α(1−w) is strictly maximized at w=α/(α+1), by differentiation. Summing and using total covered length ≥B−A proves
Σ_i 1/w_i^α ≥ C_α (B−A).
Equality occurs precisely at that width with no overlaps or unnecessary covered length; the uniform grid of root starts separated by 1/(α+1) achieves the rate asymptotically and exactly on compatible intervals. This cleanly relates the parent-and-children idea to an actual resource: α=1 (inverse observation-radius cost) has two half-steps; α=2 (inverse quadratic energy tolerance cost) has optimal 2/3-wide tests translated by 1/3, a ternary observation grid; α=3 (product of those abstract costs) yields 3/4-wide tests translated by 1/4. The latter two are hypothetical cost models, not claims about actual complexity of verifying zeta energy.

## Weighted zero-height cost, exact lower bound
For the uniform compact spherical filter, any test at (u,u+w) with exact log radius a=log(1+w/u) reads zero height T=β(u²)/(ε a), using the increasing β(u²)=60+log log(u²). By log(1+z)≤z, 1/a≥u/w. With α=1 and x∈I_i one has x≤u_i, so
T_i≥4(1−w_i)u_i β(u_i²)/ε ≥ (4/ε)∫_{I_i∩[A,B]} x β(x²) dx.
Therefore over any containment-cover certificate,
Σ_i T_i ≥ (4/ε)∫_A^B x β(x²)dx.
The half-root grid w=.5 realizes the bound to leading order as B→∞: the I_i tile the root axis, a^−1=2u+O(1), and β(u²) varies negligibly over a half-unit. Boundary and endpoint costs are lower order. Thus the sparse square/pronic family is asymptotically optimal for the sum of all individually requested height horizons among these interval-containment certificates. This does not prohibit sharing computed zeros across centers, using stronger arithmetic implications, or a different proof architecture. It makes the title's optimality precise rather than claiming all possible computational Andrica proofs must pay that cost.

We can also make explicit the two desiderata: moving width w→0 reduces the number of locations but tightens the energy allowance quadratically and increases the needed zero-height inversely; moving w→1 loosens those per-test demands but forces many overlapping tests. The root half-grid occurs by a rigorous optimization of one resource, not numerology.

## Three historical roots and peer crosswalk
- [Half-tournament tiling complement quotient square/pronic](https://github.com/eliottcassidy2000/math/commit/04cbfa8b5326bc11b561a3a635e702122c52b8a9) gives odd sizes k² versus even sizes k(k−1) in the involution fundamental domain. The same square/pronic interleaving now literally bounds the half-root prime intervals, with the quarter-square difference harmless by compositeness of pronic endpoints.
- [Pseudo-doubling and square-root half-step](https://github.com/eliottcassidy2000/math/commit/7fc2217dfcb5061613828b00701f63039d3ef879) separates a transformed coordinate from naive integer width. Using the root line makes Andrica's admissible gap length exactly1, and the covering problem becomes translation-invariant.
- [Square-root Fibonacci-prime grid and two dilation probes](https://github.com/eliottcassidy2000/math/commit/b06aa40c43e491dc1baf9fba55d11e7e809908b3) reduces global prime-prefix certification to a bounded grid of local probes. Here the grid is deterministic and the exact lower height-cost resource follows from the containment geometry.
- Fermat's three-child deficit and the peer square/pronic seam (Euler) suggested testing more structured neighboring windows instead of marginal global estimates. The α=2 tariff gives a mathematically precise ternary variant, while α=1 proves the half-root grid optimum for the stated height resource. Neither this criterion nor its sibling conditional spectral inequalities are established for the actual zeros of ζ.

The next proof question is now sharper: can we bound E_T at a sparse predetermined sequence of square/pronic geometric centers without the much stronger uniform all-Y phase cancellation hypothesis? No unconditional proof of Andrica is asserted.
