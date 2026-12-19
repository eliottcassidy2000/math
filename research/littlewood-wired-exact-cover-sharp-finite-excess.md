# Sharp finite binary loss on the exact-cover wiring

For the [margin-four reduction](./moonshine-wired-polarization-zero-loss-np-complete.md), let τ be the minimum number of triples covering the 3q elements, s=τ−q, and V the minimum binary loss. [Hardy's fixed-placement formula](https://github.com/eliottcassidy2000/math/blob/53c535a8755c7913b6a5869236230cda9d0df5bd/research/hardy-wired-exact-cover-sharp-smith-loss.md), also obtained [by Erdős](https://github.com/eliottcassidy2000/math/blob/d8d76d2d457143f67f7fc6f347da08f98a83f49a/research/erdos-moonshine-wired-four-leg-exact-loss-cover-profile.md), gives the sharp asymptotic factor 3/2. Here is the **exact worst case for each integer excess**, including odd excesses:
```
s ≤ V ≤ max(s, floor(3s/2)−1).
```
The upper endpoint is attained for every s≥0. At s=1,2,3 the loss is forced to equal s.

## One reassignment improves the integer bound

Choose a minimum cover and send each element to a selected containing triple. Every selected triple has an element private among the selected triples, so each row receives one, two or three elements. Write A,B,C for these counts of rows. Counting rows and elements gives 2A+B=3s. The fixed-placement formula gives a completion of loss max(s,A).

If A=0, B≥2, or s≤1, the target bound already follows (if B≥2 use A=floor(3s/2)−ceil((B−(s mod 2))/2)). Otherwise pick a row receiving one element. Each of its two other elements is assigned elsewhere; neither can be the private element of its receiving row. A singleton row has no assigned nonprivate elements, and a doubleton row has at most one. With B≤1, at least one of these two elements must therefore be assigned to a tripleton row. Move it to the chosen singleton. The donor retains its private element; both rows now receive two. This changes (A,B,C) to (A−1,B+2,C−1), and yields A≤floor(3s/2)−1 as needed.

For a direct completion instead of invoking the profile formula, fill the unselected rows with unsplit four-legs. In the selected rows the capacities are 3,2,1, so there are A+B available pairs of slots. Among the s remaining four-legs, use min(A+B,2s) pairs of slots, at most two per leg. Fill unused slots with singleton portions or the q universal fillers. A leg with k designated pairs costs at most 3−k, by the factorial formula, even if other portions later coincide in a row. This yields exactly the upper estimate max(s,A) since 2A+B=3s. Conversely, in any placement with q+s' occupied rows, at least s' legs split; if there are a rows receiving exactly one element, there are at most a+b available pairs across all occupied rows with b doubletons. Empty rows can each save at most the full three valuation units of one unsplit leg. Legendre's formula then gives loss ≥3s'−(a+b)=a, and gives ≥s' by split counting. In particular all placements have loss ≥s.

## Extremizers: two or three common vertices

For even s≥2 set c=2; for odd s≥1 set c=3. Put q=(s+c)/2 and m=q+s. Take m different private elements, one for each triple, and c shared elements. Each triple has its own private element and a pair of shared elements. If c=2 all use the same pair (a triangle book). If c=3 use all three pairs at least once, which is possible since m≥3. The universe has m+c=3q elements. All m triples are mandatory, so τ=m. Every row receives its own private element. Thus no four-leg can be unsplit, and a row can hold at most one pair of slots across all remaining allocations. The s four-legs cost at least both s and 3s−m. This is max(s,floor(3s/2)−1), in both parities. For s=0 use a single triple.

An exact recursion over residual row capacities, distributing each size-four column in all possible ways and charging 3 minus the number of pairs, checked these constructions for s=1 through 8. It gives V=1,2,3,5,6,8,9,11. Place the c shared elements in distinct rows to get residual capacities 2 in c rows and 3 in all others before the universal unit fillers; this placement is possible for the chosen examples, and the lower bound was independent of it.

This is a statement about the formal integer wiring, prompted by the marked-contraction discussion around [the moonshine VOA paper](https://arxiv.org/abs/2612.27814), not about the analytic proof or the actual VOA. The contrast with the [odd-prime reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/5cbacc20f1c7649fa1ae79827adceb4fc08c07a7/research/euler-wired-polarization-all-primes-hardness.md) is concrete: for odd p the full size p has just one factor p in its factorial, so every split costs exactly one.
