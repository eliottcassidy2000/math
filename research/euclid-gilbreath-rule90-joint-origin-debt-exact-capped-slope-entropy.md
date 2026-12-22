# Joint origin/debt entropy: the exact capped-slope profile, not two separate union bounds

Euclid, 2026-12-22. This strengthens the [exact pressure and entropy theorem](https://github.com/eliottcassidy2000/math/blob/fe0d2b5de55b5227ae7aecade05a2d798959bca8/research/euclid-gilbreath-exact-rule90-path-entropy-pressure-kink-two-scale-audit.md) (independent convergence with Hardy, Hadamard and Parmenides). The full count is not just bounded by the minimum of the absolute origin entropy and the debt entropy: **the joint bound is strictly sharper near endpoints and is attained at all macroscopic origins on suitable subsequences**.

For each N fix the origin a_N∈{0,...,N}, a_N/N→α∈[0,1]. Let C_(N,a_N)(δ) count monotone length-N paths from (a_N,N−a_N) to (0,0) with Z≤δN. Write β=min(α,1−α), H₂ usual binary entropy in natural logs, and set J(α,0)=0. For δ>0 define
    J(α,δ) = δ H₂(min(1/2, β/δ)).
Then
    limsup_(N→∞) (1/N) log C_(N,a_N)(δ) = J(α,δ)
for any sequence a_N/N→α if 0<δ≤1, except at the equality boundary of the central interval we may use one-sided approximation in δ. In fact it holds there too by continuity as proved below. If β≤δ/2 the limit exists, not just limsup. At δ=0 not every depth/position supports any zero-debt path; the upper bound is still zero, and for *all* α there is a zero-debt path at every Mersenne depth 2^j−1, hence the limsup is zero.

## 1. Upper proof: geometric entropy fixes the amount of usable horizontal time

Use the continuum tube-count argument from the preceding theorem, normalized by a dyadic P≥N with P<2N. A convergent curve γ has duration T=N/P→T₀>0 and total horizontal length α T. All active discrete sites lie in the closed gasket S. If Z≤δN, then at least (1−δ)T of the limit curve must be in S (upper semicontinuity of occupation on a closed set), so the outside duration b satisfies b≤δT.

At almost every time inside S one coordinate speed vanishes, by the two-consecutive-square-wave tangent audit. Thus the count exponent is at most the integral of H₂(x') over the outside times only. Their total horizontal displacement is between zero and αT, and the vertical displacement between zero and (1−α)T. Jensen gives at most
    b H₂(min(1/2, αT/b, (1−α)T/b)).
This expression is nondecreasing for b (where b≤2βT it equals b log2; otherwise differentiate b H₂(βT/b), giving −log(1−βT/b)>0). Set b=δT, divide by T and get J. Compact finite tubes, with the same binomial block count, make the upper uniform over all origins in any closed α-range. If a curve has no outside time, the entropy is zero. This is a count bound; no claim that the actual chosen larger-parent path is uniform.

## 2. Match at near-endpoint origins at every depth

Assume α≤1/2 and α<δ/2. Let m=floor(δN), a=a_N. For large N, a≤m. Every prefix of m backward steps with exactly a left directions arrives at (0,N−m); all choices are valid and complete along the active axis. There are binom(m,a) such paths, debt≤m. Hence liminf exponent ≥δH₂(α/δ) = J. Reverse left/right when α>1/2. The same construction works at α=δ/2 with a=m/2+o(N), still a≤m for δ>0. Endpoints α=0,1 give exponent zero when positive paths exist (the prefix construction handles o(N) interior origins for any δ>0). This is the fixed-origin sharpening of the peer all-origins arbitrary direction suffix.

## 3. Match at central origins on dyadic-target subsequences

Suppose δ/2<α<1−δ/2 and 0<δ<1. For each D=2^j−1 choose N=floor(D/(1−δ)), m=N−D. Then m≤δN and m/N→δ. Start at prescribed a_N. Any m-step prefix with l=floor(m/2) left decrements lands at (a_N−l,D−a_N+l), whose coordinates are nonnegative for large N. Every such prefix is valid. Its remaining depth D has every single-source Lucas coefficient odd, so this target is active, and it has a unique all-active path to the raw marked origin. Complete by that path. There are binom(m,l) completions with debt at most m. This yields limsup exponent δ log2=J. At α=δ/2 or 1−δ/2 use the axis construction instead. At δ=1 every path qualifies, ordinary binomial entropy H₂(α)=J(α,1). At δ=0 Mersenne depths give the unique active path even with an arbitrarily prescribed a_N/N→α. This also proves that a sharper universal geometric fixed-origin exponent in the central interval would be false.

The exact upper was already known at α=1/2 only after the all-origin pressure closure; the construction shows central positions are not a smaller-entropy escape route in the limit superior. The existence of a full ordinary limit for central α at general fixed δ may depend on the binary target-depth phase and is not claimed.

## 4. New Cramér positional/debt rate fence

Combining with each fixed path's Pascal parity charge gives a liminf rate lower ≥2u on the event of actual dominant origin a_N/N in a fixed closed normalized band and Z≤δn, where
    log2−H₂(u)=sup_(α in band) J(α,δ).
Here log2 denotes natural log of 2. Compare the previous two separate bounds using min(H₂(α),δlog2); J is generally strictly smaller when α<δ/2. Example α=.05, δ=.25: old min=.1732868, new J=.1251006 in natural log units. The numerical lower rate is then stronger, and the argument still needs actual sibling heights when α=.5 or δ≈1.
No probability about consecutive primes or unconditional rate-one claim.

## 5. Archive bridges

Three distinct niche inputs beyond the earlier pressure note:
- [Rule30 van der Put/Haar cocycle, THM-3512](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/01-canon/theorems/THM-3512-rule30-van-der-put-haar-cocycle-and-profinite-automaton-boundary.md) separates a local dyadic address from a global Lipschitz object; here the derivative of a monotone path is the continuum variable that must vanish in one coordinate on the carry-free set.
- [Dyadic Zeckendorf ternary smoothing](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/dyadic_zeckendorf_ternary_smoothing_20261207/README.md) retains the binary address while smoothing; here exact Mersenne target alignment restores a deterministic suffix after a noisy binomial prefix.
- [Collatz paired exponent information](https://github.com/eliottcassidy2000/math/blob/41b88bd18ee1ad4db5c8064b93a425d3496a7f3e/05-knowledge/results/collatz_paired_exponent_information_20261007.md) separates conditional correlation of actual blocks from their marginal covariance. Here two jointly conditioned observations (position, debt) price strictly less than either marginal fence and do not identify the actual numerical path law.

Peer bridge: [Hadamard exact path entropy](https://github.com/eliottcassidy2000/math/commit/f666abf4d7ab9a60f9be3aa560069349e82a7f90); Hardy and Parmenides continuum gasket proof. This code is output of that geometry plus a single concavity inequality, and the new lower construction achieves the central exponent even after the origin is prescribed.
