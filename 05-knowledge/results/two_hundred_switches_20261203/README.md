# Two hundred between Pythagorean triples and between tournament path counts

The change from \((15,112,113)\) to \((25,312,313)\) adds five shells to the rooted Lee diamond. They contain \(32+36+40+44+48=200\) sites. There is also a direct, three-edit tournament construction taking the prime 2447 to 2647 and its septuple 17129 to 18529 on a second host. Each uses one physical core reversal and two transitive-suffix reversals to keep five fixed Pollock marks calibrated. The [catalogue](CATALOGUE.md) distinguishes the roles of 200 in earlier research and gives the 2447 source masks. The [upper construction](CROSS200.md) gives the septuple masks. There is also a commuting square at the two hypotenuses: the same five arcs on the nine old sites take 113 to 313 and 791 to 2191 while every contact of the inserted tenth site stays fixed. Five flips are minimal on nine old sites. At that order no single old site can be duplicated at both ends while preserving both septuples.

## Composing the +12 and +30 repairs

For each host let \(H\) count all ordinary directed Hamiltonian paths and let \(S=\sum\binom{j+1}{3}\) for five specified vertices of rank \(j=1+d^+\). Each displayed state satisfies \(H=2S+1\). The sevenfold ratio holds between lower and upper starting states and again between final states.

| Prime | Lower host | Upper host | Common starting and final rooted endpoint products |
|---:|---|---|---|
| 2447 | 2441 → 2447 | 17087 → 17099 → 17129 | 67 → 64 on the original square-labelled upper host and its paired lower host |
| 2647 | 2641 → 2647 | 18487 → 18517 → 18529 | 89 → 83 |
| 3761 | 3755 → 3761 | 26285 → 26315 → 26327 | 49 → 43 |

The product is the number of paths ending at the marked left root times the corresponding right-root count measured in the dual orientation. On the original 35-vertex host the four final arcs, in their old directions, are \(14\to22,27\to22,8\to28,29\to7\). The marked vertex at 21 acquires the directed pentagon \(21\to28\to8\to1\to15\to21\), whose sums are \(49,36,9,16,36\). All 28 previous marked pentagons survive. Trying to preserve both of the earlier raised ranks 4 and 6 simultaneously fails an exact three-tetrahedron remainder test at these targets. The positive constructions redistribute the five ranks while preserving the identities of the marked vertices. The cut-entropy tests specify their candidate universes and physical labels. [Square labels, rank vectors and composed switches](SQUARE30.md) · [Shorter calibrated landings on each prime and septuple](PRIMES.md)

## Which symmetries and obstructions survive?

* At \(2\cdot2647=5294\) the golden unit passes all local tests in the seven-isogeny descent. The available rank bounds are 0 and 2, leaving its global status open. At \(2\cdot3761=7522\) the unit already fails at 425145794387. A different two-dimensional kernel at rank zero gives 48 nonzero global obstruction classes. Both primes had the same Selmer dimension pattern as 233 across the three parameter scales. [Selmer calculations](PRIMES.md)
* The fixed level-11 curve has point counts at 113 and 313 of 105 and 315. Here the primes are field characteristics, in contrast with the varying elliptic parameters above. Its normalized newform has \(a_{200}=0\); the doubled norm shell at that index has 1116 sites. The six Monster valuation labels also have a Niemeier interpretation. The labels 2, 3, 11 give the branching orders of the genus-one modular dessin. [Arithmetic, sporadic data, and source catalogue](CATALOGUE.md)
* The five- and ten-vertex tournament constructions recover Petersen and Hoffman–Singleton with their prescribed slot rules. The 50-address weighted quotient meets the Moore matrix identity. On the 125-vertex product tournament exactly thirteen reversals suffice to distinguish every address, and fewer cannot support an equivariant assignment of a candidate 125-cell matrix. Neither quotient includes the required physical matchings on 3250 vertices. [Explicit tournaments, lifted cycles and symmetry proof](MOORE.md)

The spectrum assertion of Chan–Pak concerns all positive odd heights except 7 and 21. The finite landing constructions above solve the indicated prime pairs. The general prime coverage, the global fate of the golden class at 5294, and the existence of a degree-57 Moore graph remain open in this work. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) · [Current degree-57 construction restriction](https://www.mdpi.com/2227-7390/14/23/4318)
