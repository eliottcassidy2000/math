# Random erased prime labels carry independent fine clocks under the shared depth path

December 10, 2026. [Shannon's tagged clock theorem](erdos50_tagged_prime_erasure_clocks_poisson_depth_20261210.md) handles prescribed comparable-size sources. [Gauss's depth path](https://github.com/eliottcassidy2000/math/commit/67e88ef09445c552cc6253e7a476f073f049f7af) and [the erasure functional limit](harmonic_erdos50_logarithmic_erasure_process_20261210.md) concern the actual random selected sources on vastly different prime scales. The two descriptions can be united by retaining one finer time mark per source and depth.

Fix 0<a<b<∞, integer depth limit L, and prime-odds tilt θ>0. For each selected p with u=log p/log N ∈ [a,b], let I_(p,l) be the index of the first selected witness r≡1 mod p^l, for 1≤l≤L. Then the marked point process
    (u, log I_(p,1)−log p, …, log I_(p,L)−L log p)
converges to the Poisson measure θ du/u with independent marks (log E_1,…,log E_L), where the E_l are iid unit exponentials. In particular, the fine error of a depth-l clock is a reflected Gumbel, even though the coarse path at depth l is just the same Poisson jump at time l u. The result also holds with the full witness point processes in place of their first times, using compact positive windows in the scaled indices.

## Conditioning leaves the high witness clocks free

The selected source locations on [a,b] converge to a simple Poisson process by the Mertens-scale Bernoulli product. Condition on the entire prime-selection field through N^b. The number of source tags is tight, and we may also assume that the number of all selected primes through N^b is at most (log N)^2. The latter cutoff has probability 1−o(1) from its O(log log N) expectation. Any early witness for a tag p in the conditioned range is negligible without a pointwise prime estimate:
    sum_(N^a≤p≤N^b) Pr(p selected)
      sum_(r≤N^b; r≡1 mod p, r>p) Pr(r selected)
    ≪_(θ,b) (log N)/N^a.
The inner sum used the ordinary integers in the progression. This rules out early witnesses for every depth simultaneously with probability 1−o(1).

With probability tending to one as δ↓0, all locations l u indexed by distinct tag-depth pairs are more than δ apart. This follows in the Poisson limit since distinct positions have a diffuse joint law, and for the same tag the distances are at least a. For fixed positive compact scaled windows s≤i/p^l≤t, the deterministic witness prime windows
    exp exp(s p^l/θ) < r ≤ exp exp(t p^l/θ)
for different pairs are then disjoint, since their p^l differ by factors at least N^δ. They all lie above the conditioned prime field. Shannon's individual-modulus probability calculation applies uniformly to N^a≤p≤N^b and fixed L: the modulus is polynomial in N, while log of the smallest window boundary is exponential in N^a. Conditional witness counts on any finite list of time intervals converge to independent Poisson counts with intensity 1 in each pair's own scaled index. The deterministic clock differs from the selected-prime index by o(p^l) uniformly on these windows in probability, by the counting expectation/variance estimates and monotonicity, unaffected by the O((log N)^2) early selections. The first-hit estimates near scaled time 0 are uniform as in the tagged proof: the preliminary progression range costs O(p^(−l/2)), and the remaining small-time window costs O(s). At large scaled time t use the no-hit probability tending to exp(−t). Letting s↓0 and t↑∞ yields the exponential marks. Removing the tightness and separation cutoffs proves the marked Poisson statement.

The formula log I_(p,l)/log N = l u + [log I_(p,l)−l log p]/log N now visibly explains the common delayed depth path and the independent finer errors without treating the exact nested witness congruences as independent. If Lb<1, these fine marked windows additionally occur before a sublinear number of prefix steps with probability tending to one, after imposing a large fixed scaled time cutoff. Hence in that regime the whole marked cloud converges jointly, independently of the macroscopic record process, by discarding the sublinear initial segment in the record finite-memory proof.
