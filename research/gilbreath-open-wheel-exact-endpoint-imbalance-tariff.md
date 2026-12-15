# Exact open full-wheel cut tariff: the archived cap forces the cut, but doesn't exclude the route

The [alternating lap bound](https://github.com/eliottcassidy2000/math/blob/254f5c2b0968c18fc46ee486171e232400e8c620/research/gilbreath-full-wheel-cut-lap-alternation.md) and [Euler's closed-wheel tariff](https://github.com/eliottcassidy2000/math/blob/a928bf5cb1827a86526001ed0b4e6be2f8229a22/research/gilbreath-closed-wheel-exact-cut-imbalance-tariff.md) leave an endpoint question. Here is the exact *open* answer with free endpoints, in the same W=255255 synchronized wheel, retaining the marked cut but imposing no other marginals or prime realization.

For N visits, let I=2K−N where K is the count on the selected side. Every admissible I in [−N,N] of the same parity as N is realized. The minimum normalized lift displacement D and hence minimum quotient cost Q=(N−1+D)/2 are
```
I=0:          D=−1
I=±1:         D=0
I≥2:          D=(I−2)W+25
I≤−3:         D=(|I|−2)W+3
I=−2,N=2:    D=3
I=−2,N≥4:    D=9 .
```
The positive and negative endpoint corrections are unequal. They are measured on the actual parity-marked units, not on an unsigned wheel circumference.

## Endpoint proof and constructions

Let e=244974 be the left endpoint of the defect edge of the cut. In each lap, w=2M−1 alternates at consecutive integer positions, with w(e)=w(e+1)=+1. Legal backward steps stay in a two-site cheap component, so no backwards defect crossing is possible and D≥−1. A short oscillating pair, chosen with suitable orientation, realizes the first two cases. A long odd forward jump obeys the original legal quotient rule.

For |I|≥2 at least |I|−1 defect edges must be crossed. If exactly that many are crossed then every one of the |I| phase blocks must be visited, have odd visit count, and start and end on the side whose sign is that of I. This is immediate by summing their alternating signed contributions. Thus the nearest possible left and right endpoints around the first and last defect are the nearest units of the specified sign. For sign + these are e−8 and e+17 (gap 25); for sign − they are e−1 and e+2 (gap 3). If more defect edges are crossed, the full extra wheel width makes a longer walk (at least (|I|−1)W+1), regardless of sign. This proves the general lower bound. The finite residues follow by the mod-W gcd check on the following local candidates: positive offsets −8,−6,−4,−2,0 and 1,3,5,7,9,11,13,15,17; only the first and last respectively can be the nearest positive units. Negative offsets −1 and 2 are both units.

For I≥2, start at e−8, visit one periodic copy of that label in each intermediate phase, and terminate at e+(I−2)W+17. These increasing jumps are all odd. Insert any required number of neutral bounces at the first phase using the cheap pair e−8↔e−7. For I≤−3 start at e−1, terminate at e+(|I|−2)W+2, and visit e+jW−7 in each intermediate phase, j=1,…,|I|−2. These are legal odd jumps and there is a cheap pair e+jW−7↔e+jW−8 for all the extra bounces. Thus the endpoint lower bounds are attained with any extra even number of visits. For I=−2 and N=2 use just e−1→e+2. For I=−2 and N≥4 the path e−7→e−8→e−1→e+2, with extra bounces on its first pair, gives D=9. For D<9 the feasible endpoint pairs at a single defect, in relative offsets, are (−1,2),(−1,4),(−5,2). Between each pair, extending each end by one to allow the cheap backstep, *there are no positive marked units*: check gcd among offsets [−6,5]. Such a walk would have no selected visit, so I=−2 forces N=2. Crossing another defect cannot improve D. This proves all cases.

## The archived cap has an exact free-endpoint gap of one visit

For N=345744867380, K₀=172872095063 and cap 259308653508:
```
K=K₀:      D_min=172871959263, Q_min=259308413321 (240187 below cap).
K=K₀−1:    D_min=172872469773, Q_min=259308668576 (15068 above cap).
```
The lower-side tariff increases by W for every further unit decrease of K. Hence **every** legal open wheel walk under this cap satisfies K≥K₀, and free endpoints can attain K=K₀. This gives a different role to the marked cut: in this unconstrained modular model it is forced by the budget, rather than an independent test that could exclude the slab. Prescribed actual endpoints, other simultaneous cuts, actual-prime occupancy, and the full Gilbreath wall all remain separate.

Three boundary comparisons: the [exact full-conductor curried rank](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) concerns the static arc function; [the named Petersen overlap](https://github.com/eliottcassidy2000/math/blob/53c7f61e1c7c1abadbe5c55fdb1996cb8ad42b00/research/paley-nine-conditioned-petersen-seam-divisor-box.md) gives different feasibility at equal cardinality; and the [marked Fermat square-root volume branch](https://github.com/eliottcassidy2000/math/blob/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf/research/fermat-normalized-volume-power-read-exact-inversion-quotient.md) tracks a different endpoint sign rather than treating it as a shared CRT bit.
