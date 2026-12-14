# The best twelve Gilbreath collar ports cannot be obtained by adding to the best eleven

Consider the [32-site core H and its 18 possible ports](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7). Among all subsets of a fixed size k, maximize the singular series S(H+A). The maximizer is unique for every size. These maximizers are nested at every consecutive size **except k=11→12**.

The common ten ports at that step are
```
-34,-24,-10,224,246,254,260,266,270,276.
```
The unique best eleven add +252; the unique best twelve instead add −18 and +240. The best add-only extension of the eleven adds +240 without dropping +252, and its singular series is smaller than that of the optimum by a factor of approximately 1/1.02457. Thus this is not a tie-breaking artifact. After adding the thirteenth port, +252 returns.

## A finite arithmetic optimization, not a heuristic truncation

The span of the whole collar is 318. For any prime p>318, the local factor of S(H+A) depends only on k. The same is true for the [normalized joint interaction and its pair-only model](https://github.com/eliottcassidy2000/math/commit/876d1a162c337fc2b8e4419d60c048a07beba395). So all three optimizations at fixed k reduce exactly to primes ≤318. The contributions depending only on k need not be calculated at all.

For each such prime, record the residue blocks not already occupied by H. A port subset uses c distinct fresh blocks and r fresh ports counting multiplicity; if m residues were open after H, its contribution to the first score is log(m−c)−log m. For normalized joint interaction subtract r[log(m−1)−log m]. The pair-only score sums the corresponding pair log factors over pairs of chosen ports.

The [integer replay](check_hardy_gilbreath_collar_port_optima_20261214.js) enumerates all 262,144 subsets and certifies each winning gap. It caches log x for 1≤x≤318 by factoring a power of two and using 25 terms of
```
log((1+z)/(1−z)) = 2 Σ_(j≥0) z^(2j+1)/(2j+1),   0≤z≤1/3.
```
At scale 10^13, the omitted tail is below one unit. Rounding each retained term down costs fewer than 25 units; factoring at most eight powers of two gives at most 234 units of error per cached logarithm. The replay accounts for the number of terms in each score and requires the winning gap to exceed twice that error. Its sums use exactly representable integers after a magnitude check. The only nonunique rows for the interaction objectives are singletons, where both are exactly one by definition.

## Pair-only optimization picks a different subset at four sizes

The normalized joint score and the pair-only score each have a unique best subset at sizes 2–18. The winners differ exactly at k=11, 13, 14 and 15. At k=11, the pair-only winner prefers +260 where the normalized joint winner prefers +270, all other ten ports being the same. This is a distinct test from the two three-port **sign** reversals: it tests the choice of optimizing subset, not the sign of a fixed subset's interaction.

The ordering concerns the exact singular series. Using it to predict an ordering of prime-extension frequencies requires Hardy–Littlewood. It does not construct the core word or change the unconditional Gilbreath cap-ten height bounds.
