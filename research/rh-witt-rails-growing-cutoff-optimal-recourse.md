# Witt return rails as the degree cutoff grows

Starting point: [the exact fixed-cutoff rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md). At precision p^k, positive multiples of p up to D are taps; i,j conflict if i+j≤D and their truncated p-adic valuations sum to more than k. Write M=p^(floor(k/2)+1); multiples of M are high, other taps low. Let χ(D) be the fixed-cutoff optimum. Count a reassignment only if a tap already present at the preceding cutoff changes its physical rail. Names of rails are kept fixed; a new tap can be assigned for free.

**Theorem.** Starting at D=p, it is possible to use exactly χ(D) rails at every cutoff while moving just one existing tap when χ grows and none when it stays fixed. These costs are independently necessary at every increase, so the total is exactly χ(D)−1. By contrast, a single frozen assignment proper for all cutoffs uses at least floor(D/M) high colors in the prefix. It can be chosen optimally among such frozen assignments, with prefix rail count max(1,floor(D/M)) at odd k and 1+floor(D/M) at even k. Both formulas apply for D≥p. The frozen-to-optimal cost ratio tends to two for fixed p,k as D grows.

## One anchor moves, not the whole tail

For q=floor((D+M)/(2M))≥2, use singleton high anchors M,...,(q−1)M and a single tail rail starting at qM. The low taps go in their own rail for even precision, or share the singleton M for odd precision. When q rises from q−1 to q for q≥3, move the old tail's first tap (q−1)M to the newly opened rail. Keep all other tail taps on their existing rail. The old tail rail now starts at qM, and its first two possible taps sum to (2q+1)M>D until the next growth. Thus no renaming, copying or mass reassignment is necessary.

The initial cutoffs fit the same rule:

* Even k=2a: start with one rail. At D=M+p^a move M off the low rail to a new high rail. At 3M and subsequent growth cutoffs, apply the anchor move, without touching the low rail.
* Odd k: keep M and the low taps together throughout. For the first increase in the ordinary case, at 3M, move 2M to an empty rail; put the new 3M tap on the same rail. The pair (2M,3M) does not yet conflict.
* For p=2, odd k≥3, the first increase is earlier, at 5M/2: move 2M then, because the low tap M/2 has just become adjacent. At 3M the new tap can join 2M without a move. The lows remain with M.

For the lower bound, at any increase the new optimal-size clique consists entirely of *already present taps*. At regular (2q−1)M cutoffs it is the first q high taps, augmented in the even case by p^a. At the other cutoffs the witness is the already-present pair (M,p^a) or (2M,M/2). An old optimal coloring necessarily gave some two of them the same rail. At least one old tap must therefore move right at that cutoff.

## The factor two is an exact frozen-assignment obstruction

Every pair of high taps eventually conflicts, so no two can ever have the same frozen rail. At odd precision M never conflicts with a low tap, giving a single permanent mixed rail for M and all lows. At even precision p^a eventually conflicts with every high tap, forcing a permanent low rail besides all high rails once the high set is present. Before M arrives the prefix needs one rail in either case, provided D≥p. These constructions realize the displayed prefix bounds together. The factor two compares a permanent assignment against a changing degree cutoff; it is not a new lower bound for a single known cutoff, for different arithmetic realizations, or for a global RH estimate.

**Structural transfer.** The named partner in the [nine-clock](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/research/paley-nine-mixed-excursion-exact-partner-return.md) explains why it matters which tap moves. The [Collatz first-hit distinction](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md) explains why taking separately optimal endpoint snapshots would not prove a prefix budget. The [metagraph marked-frame atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) suggests retaining physical rail names, rather than quietly identifying two layouts by a permutation.
