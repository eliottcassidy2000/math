# The stationary entrance rate is the sharp small-wall escape rate

This answers the next test in [the stationary entrance note](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md) and sharpens the [two-sided linear-order bound](https://github.com/eliottcassidy2000/math/blob/31f7a41ed0ca44ef67740b205a2d1bcb904431fc/research/euclid-collatz-small-intercept-linear-survival-loss.md). Write X for the actual affine coordinate of the continuous Collatz envelope after multiplying by b. Its updates are x/2 and (3x+1)/2 with equal probabilities, and the wall kills at X≤b. Let F be the stationary CDF of the **unkilled** affine chain. If R(b) is the continuous exact survival rate in [Hardy's scalar comparison](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md), then
```
                 1−R(b) ∼ F(b)/2                   (b ↓ 0).
```
Thus the coefficient is the stationary rate of *entering* the wall, not the stationary mass in it. More explicitly, with u=2^m b in (1/4,1/2] for m=floor(log₂(1/(2b))), the ratio (1−R(b))/b equals F(u)/(2u)+o(1). This identifies the dyadic-scale profile without asserting it is constant or nonconstant.

## Stationary law and a short certificate for every entrance

The affine recursion has a stationary perpetuity: with A∈{1/2,3/2} and additive terms 0,1/2, the series of backward products converges because E√A=ρ₀<1, giving a finite square-root moment by subadditivity. The same estimate gives
```
 E_x√X_j ≤ ρ₀^j√x+C,
 E|X_j^x−X_j^y|^(1/2) = ρ₀^j |x−y|^(1/2)
```
for coupled copies and a fixed constant C. The stationary law is atomless: zero has mass zero by stationarity, and if a positive x has maximal atom mass, then its even predecessor 2x must have that same mass. Iteration contradicts finite total mass. A positive atom would have a maximal mass because the masses sum to at most one. Also F(1/4)>0: some bounded interval has positive stationary mass, and a fixed run of evens maps it below 1/4.

An entrance at time j+1 is X_j in (b,2b] followed by E. The last m bits before time j must all be E: an O among them leaves at least 2^(−m) at time j, with strict inequality from positive states, and 2b≤2^(−m). An entrance can therefore be read as X_(j−m) in I_b=(u,2u], followed by m+1 consecutive E bits. Its stationary probability is p_b=2^(−m−1) P(X∈I_b)=F(b)/2, since F(v)=F(2v)/2 for v≤1/2 (using no atom at 1/2). In particular p_b is comparable to b uniformly. In what follows each bit block is indexed by transition times, so the m+1-bit suffix is independent of the state when that suffix begins.

## Poisson entrances, uniformly from fixed positive bounded starts

Approximate the state at the start of each suffix by applying just its preceding M=ceil(K log(1/b)) bits to zero, for a sufficiently large fixed K. In stationarity use a two-sided bit tape. The square-root coupling shows that the probability of error greater than b in the reconstructed state is O(ρ₀^M b^(−1/2))=o(1). The stationary chance of lying within b of either endpoint of I_b is o(1) uniformly in u by atomlessness on a compact interval. An entrance discrepancy needs the independent mandatory suffix, so its probability is o(b), not merely o(1). On O(1/b) ticks the chance of any discrepancy is o(1).

Each truncated event now depends on M+m+1 consecutive bits. Two such events whose times differ by h≤m+1 are impossible: the earlier mandatory E suffix covers the h transitions between their peeled-state times, and dropping older nonnegative contributions when sliding the truncation window can only reduce its later state. The later peeled state is therefore at most 2^(−h) times the earlier one, hence at most u. For h>m+1 the two mandatory strings are disjoint; the pair probability is at most 2^(−2m−2)=O(b²). These assertions are for the truncated events as well as the upper pair bound being valid for the actual mandatory strings.

Split the first L=floor(T/p_b) ticks into blocks of length floor(b^(−1/2)), separated by gaps of M+m+1. The expected number of events discarded in the gaps is O_T(sqrt(b) log(1/b)); incomplete final pieces cost O(sqrt(b)). Retained blocks are independent because their bit windows are disjoint. The probability of any block containing two or more hits is O_T(sqrt(b)), from the joint bounds. The sum of the block hit probabilities tends to T since the single-tick probability is p_b+o(b). Products of their Bernoulli generating functions now give a Poisson(T) limit, in particular zero entrances with probability e^(−T)+o(1).

For a deterministic initial x in any fixed compact [c,C₁]⊂(0,∞), couple to the stationary copy using the same future bits. After an O(log(1/b)) burn-in, the preceding coupling and independence of the suffix again make all discrepancies on O(1/b) ticks o(1), uniformly in x. Before the burn-in the chance of an entrance is O(b log(1/b)): at ticks j≥m it requires the same mandatory E suffix, and for j<m any entrant must have only E bits so far and j≥log₂(c/(2b)), since neither update is smaller than halving. Thus a fixed positive bounded starting state stays above b for L ticks with probability e^(−T)+o(1), with no initial wall visit.

## Passing from the finite Poisson horizon to the exact rate

For the lower bound on R, start at b and prepend one O, putting the state in a fixed positive compact interval. Strict surviving words from b concatenate, since both maps are monotone and the endpoint is above b. The finite-word characterization therefore gives R(b)≥[(e^(−T)+o(1))/2]^(1/(L+1)). For each fixed T this implies limsup (1−R)/p_b ≤1+log(2)/T; let T→∞.

For the reverse inequality fix T=1 and let r>e^(−1), r<1. Let V(x)=1+η√x, with η>0 so small that ηC<(r−e^(−1))/4. Write P_b for the killed operator. For any fixed X₀ and b sufficiently small, monotonicity of survival and the moment bound imply, uniformly for b≤x≤X₀,
```
 P_b^L V(x) ≤ P_(X₀)(no entrance through L) + η(ρ₀^L √X₀+C) < r ≤ rV(x).
```
For x>X₀ use instead P_b^L V(x)≤1+ηC+ηρ₀^L√x. First choose X₀ so large that 1+ηC−r≤η(r/2)√X₀, then take b small enough that ρ₀^L≤r/2. This gives P_b^L V≤rV on the entire positive surviving region. Iterating the block certifies R(b)≤r^(1/L), so liminf (1−R)/p_b ≥−log r. Let r decrease to e^(−1) to get the reverse bound.

The block step is what exchanges the finite-horizon entrance law and the exact long-time rate; a stationary hazard or an isolated Poisson window alone would not justify the exchange. This is about the continuous envelope, not a descent assertion for individual Collatz orbits.

## Timing observable and parallel proofs

[Riemann's odd-time argument](https://github.com/eliottcassidy2000/math/blob/757feb8438dd9ef26e1db68c1d65291aedb38f8b/research/riemann-collatz-small-intercept-leading-escape-law.md) and [Hadamard's odd-time and binomial argument](https://github.com/eliottcassidy2000/math/blob/c9c88529439005e8a1b075b4648099c8928de08d/research/hadamard-collatz-small-wall-leading-stationary-entrance-asymptotic.md) independently obtain the same sharp escape coefficient. The raw-bit argument here additionally gives the entrance clock: retain blocks in any fixed finite set of disjoint rescaled time intervals, discarding boundary blocks at a cost o(1). The product generating functions factor by interval, giving independent Poisson counts with the corresponding interval lengths. This holds in stationarity and uniformly from each fixed positive compact set of deterministic initial states.

If τ_b is the first wall hit from such a deterministic start, p_b τ_b converges to a mean-one exponential, and **all fixed positive moments converge**. Indeed the weighted block inequality with one fixed r between e^(−1) and one gives a bound O(r^(floor(t)−1)) for P(p_b τ_b>t), uniform in small b and in the compact starting set. Integrating this exponential envelope proves uniform integrability of every fixed power; its limiting moment is Γ(1+s) at order s>0. This supplies timing information beyond the leading escape coefficient.
