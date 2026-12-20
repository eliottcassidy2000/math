# What cumulative positions and interval pooling buy on identical gap decks

[Euler's addressed spike bank](https://github.com/eliottcassidy2000/math/blob/371b8a08cf9c4a4dbd95cdc05f0708a8ac281a35/research/euler-gilbreath-identical-decks-sharp-address-query-budget.md) has m hot and m cold allowed locations, alternately ordered and sufficiently separated. All size-m selections have the same ordered local decks, marked collars, span and wheel residues. The apex is A times the parity of selected hot locations. Its named-gap budget is m. For queries to **modeled cumulative positions** the exact budget is instead **2m−1**; arbitrary exact interval sums reduce it to **m**. These are adaptive worst-case counts even when the whole common packet is known.

More generally take any order of the hot and cold positions, with 2m allowed locations and exactly m spikes. Let r be the number of successive hot/cold changes in this order. The cumulative-position and interval budgets are **r** and **ceil(r/2)**. A mixed bank with p cumulative queries and i interval queries can succeed exactly when p+2i≥r, interpreting an interval reaching a known boundary as one interval query. This does not cover arbitrary noncontiguous pools, which could directly ask for the hot parity.

## Each change cut has to be touched

After removing the known baseline and dividing by the spike height, every cumulative position reports a prefix count of selected locations. An interval reports the difference of the counts at two effective cuts between allowed locations, even if the queried physical endpoints are far from the spikes. Total spike count is already known. Use the input that selects every other allowed location. At each hot/cold change cut its neighboring bits differ. Swapping those adjacent selections changes the apex and changes only the prefix count at that one effective cut. The swapped tape is another allowed fixed-size selection, which preserves the entire declared packet.

If a change cut is not an endpoint of a query on the alternating input, its swap leaves all those answers unchanged. This is also true on an adaptive path, which then cannot distinguish the two candidates. Consequently each of the r cuts must be touched. A prefix touches one, an interval at most two. This adversary uses only actual members of the synthetic equal-deck family, not unconstrained shifts of prefix heights.

For sufficiency sum the selected hot sites by telescoping prefix counts over hot runs. Only the r change cuts and the two known outer counts occur. Over F₂ their signs do not matter. Query every relevant prefix, or pair change cuts and query the interval between each pair; one unpaired cut is read using a known outer boundary. The same method can read the **integer** hot count by pairing consecutive opposite-sign coefficients and keeping the signs in the sum. If both query types are available, choose how many pairs to cover with intervals and use prefixes for any remaining single cuts.

## Sparse selections: exact cumulative recursion

With N alternating allowed sites and s selected, a block between known cuts is determined if its count is zero or its whole length. Any other block of length ≥2 has both hot and cold positions and admits a parity-changing swap of a selected and an unselected location. Thus an equality of all observed prefix counts determines the apex exactly when each remaining block is determined. For this promise, recovering the apex and fully locating the spikes have the same cumulative-query complexity.

Write F(N,s) for that complexity; F(N,0)=F(N,N)=0. The exact recurrence at 0<s<N is
```
F(N,s) = 1 + min_(1≤j<N) max_(max(0,s−N+j)≤t≤min(s,j))
                 [ F(j,t) + F(N−j,s−t) ].
```
After the first prefix answer t the two blocks have independent assignments and known totals. Future cumulative queries, even when interleaved, read just one of those two blocks after subtracting the known count of the preceding one. An adversary realizes the sum of the two worst-case complexities; solving the two in succession attains that sum.

For u=min(s,N−s)≥1 this gives Θ(u log(N/u)+u). For the lower bound, pack u disjoint consecutive blocks of size floor(N/u) with one minority position in each, supply their totals for free, and use the binary-search lower bound in each independent block. For the upper, bisect ambiguous blocks in a balanced dyadic tree; at depth j there are at most min(2^j,u) ambiguous blocks, since each requires a minority site. Summing over depths proves the order bound. In particular a single spike takes ceil(log₂ N) cumulative reads, while the balanced case reaches the exact N−1 above.

Compare the older [prime-wall Pascal interval oracle](https://github.com/eliottcassidy2000/math/blob/a12e04960ba27c10dca83f9c40b40b97e1feabe4/research/gilbreath-prime-wall-pascal-interval-query-mod8-and-higher.md): it also uses differences at two prefix vertices, but its lower bound perturbs positive parity-constrained heights. Here the perturbation is an adjacent exchange that keeps the full local deck and the constant-weight promise. All results concern synthetic tapes; none is a consecutive-prime realization or integer-wall bound.
