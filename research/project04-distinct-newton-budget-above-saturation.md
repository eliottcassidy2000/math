# Above saturation: exact rank versus address budgets for distinct Newton reads

The [no-repeat peak-two frontier](https://github.com/eliottcassidy2000/math/blob/51bf4363a4471880eaa473d51776ae4b41f860ee/research/project04-native-distinct-reports-complete-frontier.md) and [single circulant construction](https://github.com/eliottcassidy2000/math/blob/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81/research/project04-native-distinct-circulant-pair-bank.md) give the minimum number of reports. Here the remaining tradeoff is exact: how much native rank is needed if exactly R reports are used? Report functions are distinct native singletons or unordered native pairs. A valid bank needs distance h. Suppose g>h≥4, and put Q=binom(g,2).

For every feasible address count ceil(hg/2)≤R≤Q+g, the minimum native rank in units of d is
```
             max(hg, 2R−g).
```
There is no gap in the feasible interval. Only h≥4 is asserted here.

**Lower bound.** Every name needs h occurrences, even against a pair of profiles differing at this sole name, so rank ≥hg. At most g reports are singletons, so rank =2R−S≥2R−g.

**Construction below the kink.** Start from a bank attaining address ceil(hg/2) and rank hg. It has S equal to the parity of hg (zero for even, one for odd), so its pair degrees are h at unused singleton vertices and h−1 at the others. Choose pairwise disjoint existing pairs whose endpoints do not yet have singletons. For each, replace the pair by both endpoint singletons. This spends one additional address at the same rank, and distance never falls: a pair which changed is replaced by at least one changed singleton; a canceled pair may newly be detected. To reach all S=g singleton slots while keeping incidence h, require a perfect matching of the vertices initially missing singletons. The following parity cases supply it explicitly.

- If g is even, use the simple circulant on g names and match consecutive pairs (0,1),(2,3),…. There is no singleton initially.
- If g is odd and h is odd, use the odd-inventory rerouting construction with a new singleton vertex: its old vertices carry the even-order simple circulant and only antipodal edges are rerouted. Consecutive pairs still give the required matching (the even base has at least six vertices). For h=5,7 the dense-order construction in the [complete distinct frontier](https://github.com/eliottcassidy2000/math/blob/51bf4363a4471880eaa473d51776ae4b41f860ee/research/project04-native-distinct-reports-complete-frontier.md) uses exactly this operation.
- If g is odd and h is even, hg is even but g is odd. Choose the consecutive matching covering g−1 vertices. This reaches S=g−1 and R=floor((hg+g)/2), the last possible R with 2R−g≤hg. Add the remaining singleton to reach the first address count above the kink, with rank 2R−g. The added singleton is a new function.

**Above the kink.** Once all singletons are present, add any previously unused pairs. Every step costs exactly two native copies, so it keeps rank equal to 2R−g until the complete alphabet is used. Distances only improve when reports are added. This proves the frontier.

The construction separates inventory and rank, and uses an ordered matching rather than repeating equivalent probes. It is a theorem about whole-read fault codes, not a claim about noisy arithmetic coefficients or global descent.
