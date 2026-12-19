# Typical carry chambers are dyadic, and an exact XOR test for adjacent walls

Use the [growing-wheel chamber theorem](./zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md), the [marked Ferrers carry board](./hadamard-ferrers-dyadic-sandwich-carry-staircase.md), and the [64→8→4 tournament XOR quotient](./hadamard-tournament-phase-quotient-cube-petersen-factorization.md). The worst-case chamber bound can be 4^(-K) by the universal Diophantine argument, but most chambers are much wider.

**Uniform tail.** For the cuts (α−j)/2^i, i=1,…,K, truncated to (α−1,α) and including its endpoints, the number of chambers of length ≤η·2^(-K) is O(η·2^K) for 0<η<1/4. Here α=(√5−1)/2. In particular for any fixed ε>0 the fraction with length <2^(-(1+ε)K) is O(2^(-εK)); their total length is O(2^(-2εK)).

Proof: a short gap cannot have both cuts on one level. Treat endpoints as level zero. For i<j, a close pair of cuts requires
```
||(2^(j−i)−1)α|| ≤ η·2^(j−K).
```
Bad approximability of α gives a lower bound c·2^(-(j−i)) for this left side. Hence 2^i≤c^(-1)η·2^(2j−K). For a fixed i,j, each of the O(2^i) coarse cuts has at most one fine cut at that distance. Sum the geometric series in i up to the displayed cap, then over j≤K; the answer is O(η·2^K). The bound includes close pairs that fail to be adjacent, so also bounds actual short chambers.

The existing progression estimate, with its proof unchanged, therefore gives a growing sieve on *all but a vanishing fraction of chambers* at K≤(1−δ)log₂X, rather than the worst-case half-log depth. Indeed choose ε=δ/2. Outside the short exceptional set we have X|J|≥X·2^(-(1+ε)K)≥X^(δ/2). Use the same progression bound and dimension-six sieve with a sufficiently small power level D in terms of δ. With cutoff exp(√log X) the uniform main term is (X/2)|J|V(z); with cutoff X^β for sufficiently small β it gives positive almost-prime witnesses. Not an all-chambers or a simultaneous-prime statement.

**Literal automaton map.** Sort the chamber cuts, encode each position by the binary vector indicating which cuts were passed. Its adjacent difference is one named coordinate, exactly the first-difference pivot of the Ferrers board. Take any distinct named cuts j,j' and carry those pivots into a cyclic XOR strip of power-of-two size N, padding unused coordinates. The polynomial of their difference is z^j+z^j'. In moving coordinates the parity of successive Gilbreath absolute differences is P↦(1+z)P, since |a−b|≡a+b mod 2 (equivalently Rule 90 in the staggered frame). Over F₂ on this ring z^N−1=(z+1)^N. Thus the two named flips first agree at iteration N−2^v₂(|j−j'|). One flip alone remains visible until iteration N. This gives a precise seam-memory test and makes no assertion about integer-height recovery in the unbounded prime triangle.

At N=4 two opposite marks merge at row 2, and adjacent ones at row 3. On a four-vertex tournament the XOR of opposite-arc pairs likewise keeps a named binary difference before forgetting a phase, although that quotient does not by itself enact the strip dynamics. The shared operation is subtract-before-forget, not a claimed identification of the metagraph with Rule 90.

The two uses of “fourth” are separate. The spacing bound comes from a quadratic irrational and two scales of size 2^K. The [four-probe square/fourth-power decoder](./hardy-gilbreath-unlabelled-fold-reflection-moment-decoder.md) concerns how to read integer or real heights across a reflection ambiguity; neither result supplies a bound on integer prime-triangle heights.
